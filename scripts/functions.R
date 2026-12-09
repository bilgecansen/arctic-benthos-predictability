# Shared model code for the fitting scripts:
#
#   02_fit_family_biomass.R   03_fit_class_biomass.R   04_fit_total_biomass.R
#   05_fit_alpha_richness.R   06_fit_total_biomass_calibrated.R
#
# Each sources this file, calls setup_env() once, passes its own response table to
# fit_response(), and saves the results with save_response() and save_result(). The two
# randomization tests (07, 07b) source it for the same models. Every number a figure shows is
# computed here; 08_plot_figures.R and 09_make_table.R only read the saved tables, except for the
# made-up examples of fig2 and fig3, which 08 builds with concept_example() and toy_example().
#
# FIVE MODELS. Three random forests and two hierarchical GAMs over the same predictors, so the
# comparison is between model classes rather than between covariate sets:
#
#   rf_static    Depth + Lat/Long + the _spatial columns, predicted with the year's values
#                in those slots
#
#   rf_dynamic   Depth + Lat/Long + the raw spatiotemporal values
#
#   rf_svc       Depth+ Lat/Long + all four components of every in-situ variable +
#                the three temporal components of ice breakup
#
#   gam_static   the static covariates as penalised smooths, WITHOUT Lat/Long
#
#   gam_dynamic  the dynamic covariates as penalised smooths, plus a spatial smooth
#                s(Latitude, Longitude)

# ALL THREE FORESTS CARRY LATITUDE AND LONGITUDE. Position is station-constant, so its direct
# effect is confined to the station level, but carrying it explicitly frees the environmental
# variables from having to encode station identity and the trajectory components improve as a
# result.
#
# THE GAMs DO NOT GET Lat/Long AS 1-D SMOOTHS. gam_dynamic already carries position as the
# 2-D smooth s(Latitude, Longitude), and gam_static cannot take position in any form -- see
# gam_fit() for the identifiability argument and the numbers.
#
# THE GAMs use the Pedersen et al. (2019) "GS" structure -- one global smooth per covariate plus
# taxon-level deviations under a single shared penalty,
#     s(x, k = 5) + s(x, taxon, bs = "fs", m = 1, k = 5)
# so the model decides per covariate how much taxon-specific structure the data support. For a
# single series (total biomass, richness) the fs terms are undefined and the specification
# reduces to a plain GAM.
#
# GAM PREDICTIONS ARE CLAMPED to the training range of every covariate. Splines extend in a
# straight line beyond the training data, while forests cannot extrapolate at all, so without
# clamping the comparison would mix model type with extrapolation. gam_static is clamped far more
# often than gam_dynamic: it is trained on 16 station means and predicted with yearly values, so
# 9-54% of its total biomass test values per covariate fall outside the training range (0-15% for
# gam_dynamic). Unclamped, gam_static's global trajectory skill falls from -4.02 to -226 for total
# biomass and from -1.03 to -85.8 for richness (checked 2026-12-04).
#
# PHOSPHATE IS EXCLUDED from every model. Its test values run to 11.6 training standard
# deviations beyond the training maximum, and GDM shrank its I-spline to exactly zero.
#
# Ice breakup enters the svc model only, temporal components only. Between stations the ice
# variables correlate 0.77-0.97 with each other and 0.99 with latitude, so a spatial ice term
# re-labels position that Lat/Long already carry.
#
# TRAIN/TEST ONLY. 9 training years (2000, 2001, 2003-2007, 2011-2012) against 7 test years
# (2013-2019), as set in 01_wrangle_dbo_decomp_traintest.R.
#
# INCLUSION CRITERIA (prep_response), the only filter on taxa: the CSVs carry every taxon at
# every station-year. A taxon is trained at the stations where it was positive in
# >= MIN_TRAIN_YEARS training years, and modelled only if there are >= MIN_STN such stations. It
# is scored at those stations where it was also positive in >= MIN_TEST_YEARS test years, and
# only if there are >= MIN_TEST_STN such stations.
#
# SKILL (skill_of). Sequential projections station -> year -> region:year -> residual of the
# error and of the observations (four_parts), giving the spatial distribution and the global,
# regional and station trajectories, with the regional trajectory split by region;
# skill = 1 - SSE / SS_obs per part, pooled over taxa.

suppressMessages({
  library(tidyverse)
  library(ranger)
  library(mgcv)
  library(treeshap)
})

set.seed(1)
NTREE <- 2000
K <- 5
KS <- 12 # basis dimension of the spatial smooth, gam_dynamic only
MIN_STN <- 10
MIN_TEST_STN <- 5
MIN_TRAIN_YEARS <- 5
MIN_TEST_YEARS <- 5

DROP <- "Phosphate"
# removed as well in the calibrated line of analysis (06, 07b, fig4b, fig6): integrated chl a, silt
# and clay, bottom temperature, silicate
CAL_DROP <- c("integchla", "phigte5", "Temp", "Silicate")
BU <- "breakup"
TCOMP <- c("global", "regional", "residual")
comps <- c("spatial", TCOMP)
MODELS <- c("rf_static", "rf_dynamic", "rf_svc", "gam_static", "gam_dynamic")

# Reads one CSV file from the data folder.
#
# Inputs
#   f        the file name inside data/, e.g. "dbo_family.csv"
# Output
#   a tibble with the file's contents
rd <- function(f) read_csv(file.path("data", f), show_col_types = FALSE)

# The fourth-root transform, applied to biomass before modelling.
#
# Inputs
#   b        a numeric vector of non-negative values (biomass)
# Output
#   a numeric vector the length of b: each value to the power 1/4
fourth <- function(b) b^0.25

# Environment ------------------------------------------------------------------

# Splits one variable into its three temporal components within one block (training or test),
# by sequential projections station -> year -> region:year, as four_parts() does. Used for
# ice breakup, which is not in 01's table. No _spatial column is made: ice breakup enters the
# models through its temporal components only.
#
# Inputs
#   x        the station-year table of one block, with columns StationNme, DataYear and `v`
#   v        the name of the variable to split (a string, e.g. "breakup")
#   reg      the region ("1", "2" or "3") of each row of x
# Output
#   x with three new columns, <v>_global, <v>_regional and <v>_residual. The variable is
#   centred on its block mean before the split.
decompose <- function(x, v, reg) {
  stn <- factor(x$StationNme)
  yr <- factor(x$DataYear)
  ry <- factor(paste(reg, x$DataYear))
  cx <- x[[v]] - mean(x[[v]], na.rm = TRUE)
  f1 <- fitted(lm(cx ~ stn))
  f2 <- fitted(lm(cx ~ stn + yr))
  f3 <- fitted(lm(cx ~ stn + yr + ry))
  x[[paste0(v, "_global")]] <- as.numeric(f2 - f1)
  x[[paste0(v, "_regional")]] <- as.numeric(f3 - f2)
  x[[paste0(v, "_residual")]] <- as.numeric(cx - f3)
  x
}

# Builds the environmental table and the predictor lists of every model. Reads
# data/decomp_dbo_traintest.rds (from 01), drops phosphate (and any other variable in drop),
# adds ice breakup from data/dbo_env.csv and splits ice breakup within each block with
# decompose().
#
# Inputs
#   drop     the in-situ variables left out of every model: DROP (phosphate) unless given, as
#            in the main analysis; 06 also drops the variables it removes for calibration
# Output
#   a list with two elements:
#     env       the station-year table, one row per station and year in both blocks, with
#               columns set ("train" or "test"), StationNme, DataYear, DBOreg, Depth,
#               Latitude, Longitude, every variable raw and as its four components
#               (_spatial, _global, _regional, _residual), and ice breakup raw and as its three
#               temporal components
#     TM        the predictor names of every model, as character vectors: vars (the in-situ
#               variables), sp (their _spatial columns), static, dynamic, svc, rf_static and
#               rf_dynamic
setup_env <- function(drop = DROP) {
  # ice breakup; a station with no ice that year already carries its earliest ice breakup
  ice <- rd("dbo_env.csv") %>%
    select(StationNme, DataYear, all_of(BU))
  stopifnot(!anyNA(ice[[BU]]))

  env <- readRDS("data/decomp_dbo_traintest.rds") %>%
    select(-starts_with(paste0(drop, "_")), -all_of(drop)) %>%
    inner_join(ice, by = c("StationNme", "DataYear"))
  env <- bind_rows(
    decompose(
      filter(env, set == "train"),
      BU,
      filter(env, set == "train")$DBOreg
    ),
    decompose(filter(env, set == "test"), BU, filter(env, set == "test")$DBOreg)
  )

  v <- setdiff(
    sub("_spatial$", "", grep("_spatial$", names(env), value = TRUE)),
    BU
  )
  XY <- c("Latitude", "Longitude")
  TM <- list(
    vars = v,
    sp = paste0(v, "_spatial"),
    static = c("Depth", paste0(v, "_spatial")),
    dynamic = c("Depth", v),
    svc = c(
      "Depth",
      XY,
      as.vector(t(outer(v, comps, paste, sep = "_"))),
      # ice breakup enters the decomposed model as temporal components only:
      # between stations the ice variables correlate 0.99 with latitude, so a
      # spatial ice term would restate position that Lat/Long already carries
      paste0(BU, "_", TCOMP)
    )
  )
  # the forests take position as ordinary predictors; the GAM term lists stay as they are
  TM$rf_static <- c(TM$static, XY)
  TM$rf_dynamic <- c(TM$dynamic, XY)
  list(env = env, TM = TM)
}

# Puts each row's raw values for its year into the _spatial columns. This is how the static
# models predict: trained on station means, predicting with the year's values.
#
# Inputs
#   x        a table of rows to predict, with the raw and _spatial columns of every variable
#   TM       the predictor lists, E$TM from setup_env()
# Output
#   x with each <variable>_spatial column replaced by the raw <variable> column
as_static <- function(x, TM) {
  x[TM$sp] <- x[TM$vars]
  x
}

# the two model classes --------------------------------------------------------

# Fits one random forest (NTREE trees, seed 1) to the training rows of one taxon and predicts
# the rows of te.
#
# Inputs
#   terms    the names of the predictor columns
#   tr       the training rows of one taxon, with the modelled response in column resp
#   te       the rows to predict, with the same predictor columns
# Output
#   a numeric vector of predictions, one per row of te, on the modelled scale
rf_fit <- function(terms, tr, te) {
  m <- ranger(
    as.formula(paste("resp ~", paste(terms, collapse = " + "))),
    data = tr,
    num.trees = NTREE,
    seed = 1,
    num.threads = 0
  )
  as.numeric(predict(m, data = as.data.frame(te))$predictions)
}

# Limits each predictor in te to the range it covers in tr, so a GAM is never asked to
# extend a smooth beyond the training data.
#
# Inputs
#   te       the rows to predict
#   tr       the training rows
#   terms    the names of the predictor columns to limit
# Output
#   te with every column in terms raised to its training minimum where below it and lowered to
#   its training maximum where above it
clamp <- function(te, tr, terms) {
  for (k in terms) {
    te[[k]] <- pmin(pmax(te[[k]], min(tr[[k]])), max(tr[[k]]))
  }
  te
}

# Fits one hierarchical GAM (the Pedersen et al. 2019 "GS" structure) to the training rows of
# all taxa at once and predicts the rows of te.
#
# Inputs
#   terms    the names of the predictor columns, each entered as a smooth
#   tr       the training rows of all taxa, with the modelled response in column resp and
#            taxon as a factor
#   te       the rows to predict, with the same predictor columns and taxon
#   spatial  TRUE adds the spatial smooth s(Latitude, Longitude) (gam_dynamic only)
# Output
#   a numeric vector of predictions, one per row of te, on the modelled scale and truncated
#   at zero
gam_fit <- function(terms, tr, te, spatial = FALSE) {
  L <- nlevels(tr$taxon)
  rhs <- if (L > 1) {
    c(
      sprintf("s(%s, k=%d)", terms, K),
      sprintf('s(%s, taxon, bs="fs", m=1, k=%d)', terms, K)
    )
  } else {
    sprintf("s(%s, k=%d)", terms, K)
  }
  # SPATIAL SMOOTH, gam_dynamic only. NOT added to gam_static, where it is not identifiable:
  # every covariate there is already station-constant, so a 12-df smooth over 16 unique
  # locations competes with them for the same signal.
  if (spatial) {
    rhs <- c(rhs, sprintf("s(Latitude, Longitude, k=%d)", KS))
  }

  f <- as.formula(paste("resp ~", paste(rhs, collapse = " + ")))

  # select = TRUE adds a penalty on each smooth's null space, so a term can be shrunk to
  # exactly zero. With ten smooths plus ten factor-smooths on this sample size the models are
  # otherwise overparameterised.
  #
  # With more than one taxon every variable enters twice, as s(x) and s(x, taxon, bs = "fs"),
  # which is the GS structure by design, and mgcv warns "model has repeated 1-d smooths of same
  # variable" while it sets the identifiability constraints between the two. Only that warning
  # is muffled; any other still shows.
  m <- withCallingHandlers(
    bam(f, data = tr, method = "fREML", discrete = TRUE, select = TRUE),
    warning = function(w) {
      if (grepl("repeated 1-d smooths", conditionMessage(w))) {
        invokeRestart("muffleWarning")
      }
    }
  )

  # TRUNCATED AT ZERO. The response is a fourth root of a non-negative quantity, so negative
  # predictions are impossible, but a Gaussian likelihood does not know that and the family
  # rung is 26% exact zeros. Unclamped the GAMs returned values as low as -0.21 (family) and
  # -0.46 (class); the forests cannot do this because they average observed values.
  pmax(as.numeric(predict(m, newdata = clamp(te, tr, terms))), 0)
}

# The training and test tables of one response ---------------------------------

# Joins a response to the environmental table and applies the inclusion criteria, the only
# filter on taxa in the analysis. A taxon is trained at the stations where it was positive in
# >= MIN_TRAIN_YEARS training years, on every training year there, zeros included, and is
# modelled only if there are >= MIN_STN such stations. It is scored at those stations where it
# was also positive in >= MIN_TEST_YEARS test years, and only if there are >= MIN_TEST_STN such
# stations. The training rows are chosen from the training years alone. Used by fit_response(),
# trajectory_series(), shap_rf() and 07_randomization_test.R, so all of them see exactly the
# same rows.
#
# Inputs
#   d        the response table, one row per station, year and taxon, with columns
#            StationNme, DataYear, taxon and `col` (a single-series response has one taxon)
#   col      the name of the value column in d (a string: "biomass" or "richness")
#   resp     the function applied to `col` before modelling: fourth for biomass, identity
#            for richness
#   E        the list from setup_env(): env (the environmental table) and TM (the predictor
#            lists)
# Output
#   a list with two elements. Each is a table of station-year rows joined to E$env, with the
#   raw value in column value, the modelled response in column resp, and taxon as a factor
#   over the taxa that pass:
#     tr        every training row of those taxa at their training stations
#     te        the test rows that are scored
prep_response <- function(d, col, resp, E) {
  d <- d %>%
    inner_join(E$env, by = c("StationNme", "DataYear")) %>%
    mutate(value = .data[[col]], resp = resp(value))
  tr_all <- d %>%
    filter(set == "train") %>%
    group_by(taxon, StationNme) %>%
    filter(sum(value > 0) >= MIN_TRAIN_YEARS) %>%
    ungroup()
  te_all <- filter(d, set == "test")

  keep <- map_dfr(sort(unique(d$taxon)), function(tx) {
    a <- filter(tr_all, taxon == tx)
    b <- filter(te_all, taxon == tx) %>%
      filter(StationNme %in% unique(a$StationNme)) %>%
      group_by(StationNme) %>%
      filter(sum(value > 0) >= MIN_TEST_YEARS) %>%
      ungroup()
    if (
      n_distinct(a$StationNme) < MIN_STN ||
        n_distinct(b$StationNme) < MIN_TEST_STN
    ) {
      return(NULL)
    }
    b
  })
  stopifnot(nrow(keep) > 0)
  kx <- sort(unique(keep$taxon))
  list(
    tr = filter(tr_all, taxon %in% kx) %>% mutate(taxon = factor(taxon, kx)),
    te = keep %>% mutate(taxon = factor(taxon, kx))
  )
}

# One response through all five models -----------------------------------------

# Fits the five models to one response and predicts its test block: the forests taxon by
# taxon, the GAMs once across taxa.
#
# Inputs
#   d        the response table, one row per station, year and taxon, with columns
#            StationNme, DataYear, taxon and `col` (a single-series response has one taxon)
#   rung     the response's label in the output tables: "family", "class", "total" or
#            "richness"
#   col      the name of the value column in d (a string: "biomass" or "richness")
#   resp     the function applied to `col` before modelling: fourth for biomass, identity
#            for richness
#   E        the list from setup_env(): env (the environmental table) and TM (the predictor
#            lists)
# Output
#   a list with one element, preds: a tibble with one row per test row and model, and columns
#     taxon     the taxon (a single-series response has one)
#     DBOreg    the region ("1", "2" or "3")
#     stn       the station name
#     year      the sampling year
#     y         the observed value, on the modelled scale
#     model     one of MODELS
#     p         the predicted value, on the modelled scale
#     holdout   "Train/test"
#     rung      as given
fit_response <- function(d, rung, col, resp, E) {
  TM <- E$TM
  tt <- prep_response(d, col, resp, E)
  tr <- tt$tr
  te <- tt$te
  kx <- levels(tr$taxon)

  # forests are fitted taxon by taxon, GAMs once across taxa
  rf_p <- map_dfr(kx, function(tx) {
    a <- filter(tr, taxon == tx)
    b <- filter(te, taxon == tx)
    tibble(
      taxon = tx,
      stn = b$StationNme,
      year = b$DataYear,
      rf_static = rf_fit(TM$rf_static, a, as_static(b, TM)),
      rf_dynamic = rf_fit(TM$rf_dynamic, a, b),
      rf_svc = rf_fit(TM$svc, a, b)
    )
  })
  gam_p <- tibble(
    taxon = as.character(te$taxon),
    stn = te$StationNme,
    year = te$DataYear,
    gam_static = gam_fit(TM$static, tr, as_static(te, TM)),
    gam_dynamic = gam_fit(TM$dynamic, tr, te, spatial = TRUE)
  )

  out <- tibble(
    taxon = as.character(te$taxon),
    DBOreg = te$DBOreg,
    stn = te$StationNme,
    year = te$DataYear,
    y = te$resp
  ) %>%
    left_join(rf_p, by = c("taxon", "stn", "year")) %>%
    left_join(gam_p, by = c("taxon", "stn", "year"))
  stopifnot(nrow(out) == nrow(te), !anyNA(out))

  list(
    preds = out %>%
      pivot_longer(all_of(MODELS), names_to = "model", values_to = "p") %>%
      mutate(holdout = "Train/test", rung = rung)
  )
}

# Decomposition of a test block --------------------------------------------------

# Splits one vector over one taxon's block into four parts, by sequential projections
# station -> year -> region:year -> residual. The four parts add up to v minus its mean.
#
# Inputs
#   v        a numeric vector, one value per station-year row (observed, predicted, error or
#            SHAP values)
#   stn      the station name of each element of v
#   year     the year of each element of v
#   reg      the region ("1", "2" or "3") of each element of v
# Output
#   a list of four numeric vectors, each the length of v:
#     spatial   the station means, centred on the grand mean
#     global    the year effect after the station means
#     regional  each region's departure from the year effect
#     station   what is left at one station in one year
four_parts <- function(v, stn, year, reg) {
  ry <- paste(reg, year)
  f1 <- fitted(lm(v ~ factor(stn)))
  f2 <- fitted(lm(v ~ factor(stn) + factor(year)))
  f3 <- fitted(lm(v ~ factor(stn) + factor(year) + factor(ry)))
  list(
    spatial = as.numeric(f1 - mean(v)),
    global = as.numeric(f2 - f1),
    regional = as.numeric(f3 - f2),
    station = as.numeric(v - f3)
  )
}

# The six parts of fig4: the regional piece is split by region.
PARTS <- c("ab", "tr_global", "tr_1", "tr_2", "tr_3", "st")

# Picks one of the six parts out of the result of four_parts().
#
# Inputs
#   q        the list returned by four_parts()
#   k        the key of the part, one of PARTS: "ab" (spatial distribution), "tr_global"
#            (global trajectory), "tr_1", "tr_2", "tr_3" (regional trajectory of DBO 1, 2, 3)
#            or "st" (station trajectory)
#   reg      the region ("1", "2" or "3") of each element of the vector q was made from
# Output
#   a numeric vector the length of that vector: the part's value on every row. For tr_1 to
#   tr_3 it is the regional part on that region's rows and zero elsewhere.
part_of <- function(q, k, reg) {
  switch(
    k,
    ab = q$spatial,
    tr_global = q$global,
    tr_1 = q$regional * (reg == "1"),
    tr_2 = q$regional * (reg == "2"),
    tr_3 = q$regional * (reg == "3"),
    st = q$station
  )
}

# Sums of squares of one vector in each of the six parts.
#
# Inputs
#   v        a numeric vector, one value per station-year row (observed values or errors)
#   stn      the station name of each element of v
#   year     the year of each element of v
#   reg      the region ("1", "2" or "3") of each element of v
# Output
#   a numeric vector of six sums of squares, in the order of PARTS
part_ss <- function(v, stn, year, reg) {
  q <- four_parts(v, stn, year, reg)
  map_dbl(PARTS, function(k) sum(part_of(q, k, reg)^2))
}

# Skill ----------------------------------------------------------------------------

# Skill of every model in each of the six parts, pooled over the taxa:
#   skill = 1 - SSE / SS_obs
# SSE is the sum of squares of the error (observed - predicted) in that part and SS_obs that of
# the observations, each summed over the taxa before the ratio is taken.
#
# Inputs
#   preds    the predictions table from fit_response(): one row per test row and model, with
#            columns rung, model, taxon, stn, DBOreg, year, y (observed) and p (predicted)
# Output
#   a tibble with one row per rung, model and part, and columns
#     rung      as in preds
#     model     as in preds
#     part      one of PARTS
#     n_taxa    the number of taxa scored
#     SSE       the error sum of squares in that part, summed over taxa
#     SS_obs    the observed sum of squares in that part, summed over taxa
#     skill     1 - SSE / SS_obs
skill_of <- function(preds) {
  preds %>%
    group_split(rung, model) %>%
    map_dfr(function(x) {
      tx <- group_split(x, taxon)
      ss <- map_dfr(tx, function(t) {
        tibble(
          part = PARTS,
          SSE = part_ss(t$y - t$p, t$stn, t$year, t$DBOreg),
          SS_obs = part_ss(t$y, t$stn, t$year, t$DBOreg)
        )
      })
      ss %>%
        group_by(part) %>%
        summarise(SSE = sum(SSE), SS_obs = sum(SS_obs), .groups = "drop") %>%
        mutate(
          rung = x$rung[1],
          model = x$model[1],
          n_taxa = length(tx),
          skill = 1 - SSE / SS_obs
        ) %>%
        arrange(match(part, PARTS))
    }) %>%
    select(rung, model, part, n_taxa, SSE, SS_obs, skill)
}

# Marks the best model in each cell of fig4a: the one with the highest skill in that rung and
# part.
#
# Inputs
#   skill    the skill table from skill_of()
# Output
#   the same table with one more column, best: TRUE for the best model in each rung and part,
#   FALSE for the others
best_per_cell <- function(skill) {
  skill %>%
    group_by(rung, part) %>%
    mutate(best = row_number() == which.max(skill)) %>%
    ungroup()
}

# Bias ------------------------------------------------------------------------------

# Every part is a deviation from a taxon's mean, so the level of the predictions is not in them.
# It is the fifth term of the same split of the squared error, checked for every taxon:
#   SSE_total = n * bias^2 + SSE_spatial + SSE_global + SSE_regional + SSE_station
# with bias = mean(predicted) - mean(observed) on the modelled scale. Pooled over a rung's taxa
# as a ratio of sums, so a rare taxon with a near-zero mean cannot inflate the percentage:
#   pct    = 100 * sum(n * bias) / sum(n * mean observed)
#
# Inputs
#   preds    the predictions table from fit_response(): one row per test row and model, with
#            columns rung, model, taxon, stn, DBOreg, year, y (observed) and p (predicted)
# Output
#   a tibble with one row per rung and model, and columns
#     rung      as in preds
#     model     as in preds
#     bias      mean predicted - mean observed on the modelled scale, pooled over the taxa
#     obs       the mean observed value on the modelled scale, pooled likewise
#     pct       the bias in percent of the observed mean, 100 * bias / obs
#     share     the percent of the total squared error carried by the bias
bias_of <- function(preds) {
  preds %>%
    group_split(rung, model) %>%
    map_dfr(function(x) {
      r <- map_dfr(group_split(x, taxon), function(t) {
        e <- t$y - t$p
        n <- length(e)
        s <- map_dbl(four_parts(e, t$stn, t$year, t$DBOreg), function(z) {
          sum(z^2)
        })
        stopifnot(abs(sum(e^2) - (n * mean(e)^2 + sum(s))) < 1e-8)
        tibble(
          n = n,
          bias = mean(t$p) - mean(t$y),
          obs = mean(t$y),
          sse = sum(e^2),
          sse_bias = n * mean(e)^2
        )
      })
      tibble(
        rung = x$rung[1],
        model = x$model[1],
        bias = sum(r$n * r$bias) / sum(r$n),
        obs = sum(r$n * r$obs) / sum(r$n),
        pct = 100 * bias / obs,
        share = 100 * sum(r$sse_bias) / sum(r$sse)
      )
    })
}

# A conceptual example (fig2) ------------------------------------------------------------

# The made-up numbers behind fig2: why spatiotemporal predictions can look good while site-level
# predictions do not. NOT DATA. Nine sites spread along a gradient, 20 years each. The predictions
# get each site's level about right but wiggle from year to year on their own; the observations
# wiggle too, but within a site not with the predictions, so each site's regression line is
# nearly flat (its slope is drawn close to zero) while all site-years together line up well.
#
# Inputs
#   none (the random numbers are fixed with set.seed)
# Output
#   a list with three tibbles:
#     points    one row per site and year: site (1-9, in order along the gradient), year, pred
#               (the prediction) and obs (the observation)
#     means     one row per site: site, and its mean pred and obs
#     lines     one row per site: site, and the ends of its regression line of obs on pred, drawn
#               over the middle 90% of its predictions (x, xend, y, yend)
concept_example <- function() {
  set.seed(4)
  n_site <- 9
  n_year <- 20
  site_mean <- seq(1, 9, length.out = n_site) + rnorm(n_site, 0, 0.12)
  site_slope <- rnorm(n_site, 0, 0.12)
  points <- expand_grid(site = seq_len(n_site), year = seq_len(n_year)) %>%
    mutate(
      mu = site_mean[site],
      wiggle = rnorm(n(), 0, 0.55),
      pred = mu + rnorm(n_site, 0, 0.25)[site] + wiggle,
      noise = rnorm(n(), 0, 0.75)
    ) %>%
    group_by(site) %>%
    # within a site the observations' noise is made uncorrelated with the predictions, so each
    # site's slope is the one drawn above
    mutate(
      noise = residuals(lm(noise ~ wiggle)),
      obs = mu + noise + site_slope[site] * (wiggle - mean(wiggle))
    ) %>%
    ungroup()
  means <- points %>%
    group_by(site) %>%
    summarise(pred = mean(pred), obs = mean(obs))
  lines <- points %>%
    group_by(site) %>%
    group_modify(function(x, k) {
      f <- coef(lm(obs ~ pred, data = x))
      r <- quantile(x$pred, c(0.05, 0.95))
      tibble(x = r[1], xend = r[2], y = f[1] + f[2] * r[1], yend = f[1] + f[2] * r[2])
    }) %>%
    ungroup()
  list(points = select(points, site, year, pred, obs), means = means, lines = lines)
}

# An illustrative example (fig3) -------------------------------------------------------

# The made-up numbers behind fig3, the workflow diagram. NOT DATA. Nine stations, three in each
# of three regions, over nine training years and seven test years.
#
# PREDICTIONS. The observations of the test years are a grand mean plus a station effect, a year
# effect shared by all stations, a year effect of each region and noise. The predictions recover
# these to different degrees: most of the station and shared year effects, region 1's year effect
# well, region 2's partly, region 3's the wrong way round, and little of the noise.
#
# SHAP VALUES. Two made-up variables. Each carries a share of every part of the predictions, and
# the shares of a part add up to one, so the two variables' values add up to the predictions
# minus their mean, as SHAP values add up to the predictions minus a baseline. Variable 1 carries
# most of the spatial distribution and variable 2 most of the trajectories.
#
# The parts come from the analysis's own four_parts(), and a variable's contribution to the skill
# of a part is calculated as in shap_attribution(), except that the three regions are pooled.
#
# SERIES. The time series of the diagram's first step, for the four stations it draws: an
# ecological response, whose test years are the observations above, and an environmental
# variable. Every series is centred on its own mean.
#
# Inputs
#   none
# Output
#   a list with three elements:
#     grids     a tibble with one row per grid, station and test year, and columns
#                 what      "Predictions", "Variable 1" or "Variable 2" (its SHAP values)
#                 part      "total" (minus its mean), "spatial", "global", "regional" or "station"
#                 station   1 to 9
#                 region    1 to 3
#                 year      1 to 7
#                 v         the value; within what, the four parts add up to the total
#     contrib   a tibble with one row per part and variable, and columns part, var ("Variable 1"
#               or "Variable 2") and contrib; within a part they add up to its skill
#     series    a tibble with one row per series and year, and columns kind ("response" or
#               "environment"), station (1, 2, 3 or 9), t (1 to 9 training years, 10 to 16 test
#               years) and v
toy_example <- function() {
  set.seed(3)
  d <- expand_grid(station = 1:9, year = 1:7) %>%
    mutate(region = rep(1:3, each = 3)[station])
  effect <- c(-1.4, -0.8, -0.3, -0.5, 0.2, 0.6, 0.3, 0.9, 1.5)
  effect_p <- 0.8 * effect + c(0.35, -0.25, 0.1, 0.3, -0.35, 0.05, 0.15, -0.1, -0.2)
  shared <- c(-0.5, 0.2, 0.6, -0.1, 0.4, -0.6, 0)
  regional <- rbind(
    c(0.35, -0.25, 0.1, 0.4, -0.35, -0.1, -0.15),
    c(-0.2, 0.3, -0.35, 0.15, 0.25, 0.3, -0.45),
    c(0.25, 0.1, -0.3, -0.35, 0.2, 0.05, 0.05)
  )
  recovered <- c(0.9, 0.4, -0.5) # how much of each region's year effect is predicted
  noise <- rnorm(nrow(d), 0, 0.15)
  ry <- cbind(d$region, d$year)
  y <- 5 + effect[d$station] + shared[d$year] + regional[ry] + noise
  p <- 4.75 +
    effect_p[d$station] +
    0.7 * shared[d$year] +
    recovered[d$region] * regional[ry] +
    0.2 * noise +
    rnorm(nrow(d), 0, 0.12)
  parts <- function(v) four_parts(v, d$station, d$year, d$region)
  qy <- parts(y)
  qp <- parts(p)

  # the share of each part of the predictions that each variable carries
  share <- list(
    "Variable 1" = c(spatial = 0.88, global = -0.12, regional = 0.25, station = 0.5),
    "Variable 2" = c(spatial = 0.12, global = 1.12, regional = 0.75, station = 0.5)
  )
  shap <- map(share, function(s) {
    reduce(map(names(qp), function(k) s[[k]] * qp[[k]]), `+`)
  })
  stopifnot(max(abs(reduce(shap, `+`) - (p - mean(p)))) < 1e-8)

  grids <- imap_dfr(c(list(Predictions = p - mean(p)), shap), function(v, what) {
    imap_dfr(c(list(total = v), parts(v)), function(z, part) {
      mutate(d, what = what, part = part, v = z)
    })
  })

  contrib <- expand_grid(part = names(qp), var = names(shap)) %>%
    mutate(
      contrib = map2_dbl(part, var, function(k, j) {
        gj <- parts(shap[[j]])[[k]]
        (2 * sum(qy[[k]] * gj) - sum(gj * qp[[k]])) / sum(qy[[k]]^2)
      })
    )
  skill <- map2_dbl(qy, qp, function(a, b) 1 - sum((a - b)^2) / sum(a^2))
  stopifnot(max(abs(tapply(contrib$contrib, contrib$part, sum)[names(skill)] - skill)) < 1e-8)

  set.seed(8)
  drawn <- c(1, 2, 3, 9)
  before <- c(0.35, -0.25, 0.4, 0.05, -0.5, 0.3, -0.1, 0.4, -0.05)
  wave <- c(0.1, 0.5, 0.2, -0.3, -0.5, 0, 0.4, 0.1, -0.4, -0.5, 0, 0.5, 0.1, -0.2, 0.5, 0.3)
  response <- bind_rows(
    expand_grid(station = drawn, t = 1:9) %>%
      mutate(v = before[t] + rnorm(n(), 0, 0.25)),
    d %>%
      mutate(t = year + 9, v = y - mean(y) - qy$spatial) %>%
      filter(station %in% drawn) %>%
      select(station, t, v)
  )
  environment <- expand_grid(station = drawn, t = 1:16) %>%
    mutate(v = wave[t] + rnorm(n(), 0, 0.2))
  series <- bind_rows(response = response, environment = environment, .id = "kind") %>%
    group_by(kind, station) %>%
    mutate(v = v - mean(v)) %>%
    ungroup()

  list(grids = grids, contrib = contrib, series = series)
}

# Trajectories ------------------------------------------------------------------------

# Skill of one plotted trajectory over the test years. Unlike skill_of(), the observed sum of
# squares is taken around the series' own mean.
#
# Inputs
#   o        the observed series, one value per test year
#   p        the predicted series, for the same years
# Output
#   a single number, 1 - sum((o - p)^2) / sum((o - mean(o))^2)
traj_skill <- function(o, p) 1 - sum((o - p)^2) / sum((o - mean(o))^2)

# The observed and predicted trajectories of a single-series response (total biomass, richness),
# for every model, as drawn in fig6. Observed in both blocks, predicted in the test block only.
# Each block is decomposed on its own, as in skill_of(), so the series are the parts fig4 scores.
# Their traj_skill() is close to fig4's skill but not equal: it scores yearly means, each year
# once, where skill_of() scores every station-year.
#
# Inputs
#   d        the response table, one row per station, year and taxon, with columns
#            StationNme, DataYear, taxon and `col` (a single-series response has one taxon)
#   col      the name of the value column in d (a string: "biomass" or "richness")
#   resp     the function applied to `col` before modelling: fourth for biomass, identity
#            for richness
#   E        the list from setup_env(): env (the environmental table) and TM (the predictor
#            lists)
#   preds    the predictions table from fit_response() for the same response
# Output
#   a tibble with one row per model, panel, view, year and block, and columns
#     model     one of MODELS
#     panel     "Global" (all stations) or "DBO 1", "DBO 2", "DBO 3" (that region's stations)
#     view      "trajectory": the global part for Global, the regional part for a region;
#               "mean": the plain mean of the panel's stations, nothing removed
#     year      the sampling year
#     set       the block, "train" or "test"
#     Observed  the observed series, averaged over the panel's stations
#     Predicted the predicted series, averaged likewise; NA in the training block
#     skill     traj_skill() of the series over the test years, repeated on every row
trajectory_series <- function(d, col, resp, E, preds) {
  tr <- prep_response(d, col, resp, E)$tr
  stopifnot(nlevels(tr$taxon) == 1)
  obs_tr <- tibble(
    stn = tr$StationNme,
    DBOreg = tr$DBOreg,
    year = tr$DataYear,
    y = tr$resp,
    p = NA_real_,
    set = "train"
  )
  map_dfr(unique(preds$model), function(m) {
    te <- preds %>%
      filter(model == m) %>%
      transmute(stn, DBOreg, year, y, p, set = "test")
    rows <- bind_rows(obs_tr, te) %>%
      group_split(set) %>%
      map_dfr(function(b) {
        a <- four_parts(b$y, b$stn, b$year, b$DBOreg)
        f <- if (b$set[1] == "test") {
          four_parts(b$p, b$stn, b$year, b$DBOreg)
        } else {
          list(global = NA_real_, regional = NA_real_)
        }
        mutate(
          b,
          og = a$global,
          pg = f$global,
          orr = a$regional,
          prr = f$regional
        )
      })
    map_dfr(c("Global", "DBO 1", "DBO 2", "DBO 3"), function(pn) {
      r <- if (pn == "Global") {
        mutate(rows, o = og, q = pg)
      } else {
        filter(rows, paste("DBO", DBOreg) == pn) %>% mutate(o = orr, q = prr)
      }
      bind_rows(
        r %>%
          group_by(year, set) %>%
          summarise(
            Observed = mean(o),
            Predicted = mean(q),
            .groups = "drop"
          ) %>%
          mutate(view = "trajectory"),
        r %>%
          group_by(year, set) %>%
          summarise(
            Observed = mean(y),
            Predicted = mean(p),
            .groups = "drop"
          ) %>%
          mutate(view = "mean")
      ) %>%
        mutate(panel = pn)
    }) %>%
      mutate(model = m)
  }) %>%
    group_by(model, panel, view) %>%
    mutate(
      skill = traj_skill(Observed[set == "test"], Predicted[set == "test"])
    ) %>%
    ungroup() %>%
    select(model, panel, view, year, set, Observed, Predicted, skill)
}

# SHAP values of rf_dynamic on the test block ----------------------------------

# TreeSHAP of rf_dynamic for every test row of a single-series response (total biomass): the same
# forest fit_response() fits (same rows, terms, seed and trees), so p equals the saved prediction.
# Background = the training rows. Each prediction splits exactly into a baseline plus one value
# per feature, p = base + sum(phi). shap_attribution() turns them into the contributions of fig5.
#
# Inputs
#   d        the response table, one row per station, year and taxon, with columns
#            StationNme, DataYear, taxon and `col` (a single-series response has one taxon)
#   col      the name of the value column in d (a string: "biomass" or "richness")
#   resp     the function applied to `col` before modelling: fourth for biomass, identity
#            for richness
#   E        the list from setup_env(): env (the environmental table) and TM (the predictor
#            lists)
# Output
#   a tibble with one row per test row and predictor, and columns
#     model     "rf_dynamic"
#     stn       the station name
#     DBOreg    the region ("1", "2" or "3")
#     year      the sampling year
#     y         the observed value, on the modelled scale
#     p         the forest's prediction, on the modelled scale
#     base      the baseline, the same on every row
#     feature   the predictor (Latitude and Longitude separately)
#     phi       its SHAP value on that row
shap_rf <- function(d, col, resp, E) {
  terms <- E$TM$rf_dynamic
  tt <- prep_response(d, col, resp, E)
  tr <- tt$tr
  te <- tt$te
  stopifnot(nlevels(tr$taxon) == 1)
  m <- ranger(
    as.formula(paste("resp ~", paste(terms, collapse = " + "))),
    data = tr,
    num.trees = NTREE,
    seed = 1,
    num.threads = 0
  )
  p <- as.numeric(predict(m, data = as.data.frame(te))$predictions)
  sh <- as.matrix(
    treeshap(
      ranger.unify(m, as.data.frame(tr[terms])),
      as.data.frame(te[terms]),
      verbose = FALSE
    )$shaps
  )[, terms, drop = FALSE]
  base <- p - rowSums(sh)
  stopifnot(diff(range(base)) < 1e-8) # one baseline for the whole test block
  as_tibble(sh) %>%
    mutate(
      model = "rf_dynamic",
      stn = te$StationNme,
      DBOreg = te$DBOreg,
      year = te$DataYear,
      y = te$resp,
      p = p,
      base = base
    ) %>%
    pivot_longer(all_of(terms), names_to = "feature", values_to = "phi")
}

# SHAP attribution of skill ------------------------------------------------------------

# How each variable moves rf_dynamic's skill in each of the six parts, and its bias. fig5 draws the
# skill in every part but the station trajectory.
# Each test prediction splits exactly into a baseline plus one SHAP value per variable,
# p = base + sum_j phi_j, with latitude and longitude summed into one variable, Position. Every
# part is a linear projection g of the test block (for a region, restricted to its rows), so
# g(p) = sum_j g(phi_j) and the constant baseline drops out. A part's skill then splits exactly
# across variables. A positive contribution moves the predicted part toward
# the observed one, a negative one away.
#
# The bias is a mean, which is linear too, but a mean keeps constants, so the baseline stays in
# as a term of its own (var "Baseline"): the bias the forest would have with every variable at
# its training average. As a percent of the observed mean, as in the table written by 09:
#   bias = (base - mean(y)) + sum_j mean(phi_j)
#
# Inputs
#   sh       the SHAP table from shap_rf()
#   preds    the predictions table from fit_response() for the same response, used only to
#            check that the SHAP forest's predictions equal the saved ones of the same model
# Output
#   a tibble with one row per part and variable, and columns
#     part      one of PARTS, or "bias"
#     total     the part's skill; for part "bias", the bias in percent of the observed mean
#     var       the variable (Latitude and Longitude summed into Position); part "bias" also
#               has "Baseline"
#     contrib   the variable's share of total; within a part the contributions add up to total
shap_attribution <- function(sh, preds) {
  model <- unique(sh$model)
  stopifnot(length(model) == 1)
  x <- sh %>%
    select(-model) %>%
    mutate(
      var = ifelse(feature %in% c("Latitude", "Longitude"), "Position", feature)
    ) %>%
    group_by(stn, DBOreg, year, y, p, base, var) %>%
    summarise(phi = sum(phi), .groups = "drop") %>%
    pivot_wider(names_from = var, values_from = phi)
  vars <- setdiff(names(x), c("stn", "DBOreg", "year", "y", "p", "base"))
  stopifnot(max(abs(x$base + rowSums(x[vars]) - x$p)) < 1e-8)
  # the SHAP forest is the saved forest of the same model
  m <- inner_join(
    select(x, stn, year, p),
    preds %>% filter(model == !!model) %>% select(stn, year, p),
    by = c("stn", "year")
  )
  stopifnot(nrow(m) == nrow(x), max(abs(m$p.x - m$p.y)) < 1e-8)

  q <- map(c(list(y = x$y, p = x$p), as.list(x[vars])), function(v) {
    four_parts(v, x$stn, x$year, x$DBOreg)
  })
  skill <- map_dfr(PARTS, function(k) {
    gy <- part_of(q$y, k, x$DBOreg)
    gp <- part_of(q$p, k, x$DBOreg)
    SS <- sum(gy^2)
    skill <- 1 - sum((gy - gp)^2) / SS
    ck <- map_dbl(vars, function(v) {
      gj <- part_of(q[[v]], k, x$DBOreg)
      (2 * sum(gy * gj) - sum(gj * gp)) / SS
    })
    stopifnot(abs(sum(ck) - skill) < 1e-8)
    tibble(part = k, total = skill, var = vars, contrib = ck)
  })

  ybar <- mean(x$y)
  bias <- tibble(
    part = "bias",
    total = 100 * (mean(x$p) - ybar) / ybar,
    var = c("Baseline", vars),
    contrib = unname(100 * c(x$base[1] - ybar, colMeans(x[vars])) / ybar)
  )
  stopifnot(abs(sum(bias$contrib) - bias$total[1]) < 1e-8)
  bind_rows(skill, bias)
}

# Saving ------------------------------------------------------------------------------

# Saves one result table.
#
# Inputs
#   x        the object to save, usually a tibble
#   name     the response's file name, e.g. "total_biomass"
#   what     the kind of result, e.g. "trajectories"
# Output
#   nothing returned; writes data/<name>_<what>.rds
save_result <- function(x, name, what) {
  saveRDS(x, sprintf("data/%s_%s.rds", name, what))
}

# Saves the three standard tables of one response: its predictions, its skill (with the best
# model per part, from skill_of() and best_per_cell()) and its bias (from bias_of()).
#
# Inputs
#   res      the list returned by fit_response()
#   name     the response's file name, e.g. "total_biomass"
# Output
#   nothing returned; writes data/<name>_preds.rds, data/<name>_skill.rds and
#   data/<name>_bias.rds
save_response <- function(res, name) {
  save_result(res$preds, name, "preds")
  save_result(best_per_cell(skill_of(res$preds)), name, "skill")
  save_result(bias_of(res$preds), name, "bias")
}
