# 07b  Randomization test of fig3b (total biomass after calibration)
#
# fig3b shows, for total biomass with CAL_DROP removed (06), the skill of every one of the five
# models in each part of the decomposition. This tests each of those values against the same
# model trained on randomized data, as 07 does for fig3a.
#
# WHICH VALUES. Every model and part whose skill is above zero. fig3b draws the others faded.
#
# RANDOMIZATION. As 07: the training response is shuffled among all the training rows, across
# stations and years together, which breaks the link between environment and response. Only
# training rows are shuffled. The model is refitted on the shuffled data with the calibrated
# predictors and the same settings as 06, and predicts the real test rows.
#
# p VALUE. One-sided: the share of shuffles whose skill reaches the observed skill,
# p = #{randomized skill >= observed} / N, with N = 1000. p = 0 means no shuffle reached it.
#
# The observed skill is read from the skill table of 06, and the script checks that refitting
# each model on the unshuffled data reproduces its saved predictions.
#
# Input   data/total_biomass_calibrated_{preds,skill}.rds (06); data/dbo_class.csv,
#         data/decomp_dbo_traintest.rds and data/dbo_env.csv, via functions.R
# Output  data/randomization_test_calibrated.rds   one row per tested model and part: part,
#                                                  model, observed skill, mean randomized skill,
#                                                  p
#
# Runs on every core (separate R processes; forked workers crash in the numeric libraries on
# macOS).

suppressMessages({
  library(tidyverse)
  library(ranger)
  library(mgcv)
  library(parallel)
})
source("scripts/functions.R")

N_SHUFFLE <- 1000
CORES <- detectCores()

E <- setup_env(drop = c(DROP, CAL_DROP))
TM <- E$TM
TT <- prep_response(
  rd("dbo_class.csv") %>%
    filter(class == "Total") %>%
    rename(taxon = class),
  "biomass",
  fourth,
  E
)

# ---- one model's test-block predictions, as in fit_response() ----------------
predict_one <- function(mod, tr, te, threads = 0) {
  p <- if (startsWith(mod, "rf_")) {
    terms <- switch(
      mod,
      rf_static = TM$rf_static,
      rf_dynamic = TM$rf_dynamic,
      rf_svc = TM$svc
    )
    nd <- if (mod == "rf_static") as_static(te, TM) else te
    m <- ranger(
      as.formula(paste("resp ~", paste(terms, collapse = " + "))),
      data = tr,
      num.trees = NTREE,
      seed = 1,
      num.threads = threads
    )
    as.numeric(predict(m, data = as.data.frame(nd))$predictions)
  } else {
    switch(
      mod,
      gam_static = gam_fit(TM$static, tr, as_static(te, TM)),
      gam_dynamic = gam_fit(TM$dynamic, tr, te, spatial = TRUE)
    )
  }
  tibble(
    taxon = as.character(te$taxon),
    DBOreg = te$DBOreg,
    stn = te$StationNme,
    year = te$DataYear,
    y = te$resp,
    p = p
  )
}

# ---- observed skill of every model and part, from 06 --------------------------
saved <- readRDS("data/total_biomass_calibrated_preds.rds")
obs <- readRDS("data/total_biomass_calibrated_skill.rds") %>%
  select(part, model, skill)
stopifnot(nrow(obs) == 30)
# the values tested: above zero
obs <- filter(obs, skill > 0)
NEED <- unique(obs$model)

for (mod in NEED) {
  f <- predict_one(mod, TT$tr, TT$te)
  m <- inner_join(f, filter(saved, model == mod), by = c("taxon", "stn", "year"))
  stopifnot(nrow(m) == nrow(f), max(abs(m$p.x - m$p.y)) < 1e-8)
}

# ---- randomized skills -------------------------------------------------------
one_shuffle <- function(i) {
  set.seed(10000 + i)
  map_dfr(NEED, function(mod) {
    tr <- mutate(TT$tr, resp = sample(resp))
    predict_one(mod, tr, TT$te, threads = 1) %>%
      mutate(rung = "total", model = mod) %>%
      skill_of() %>%
      select(model, part, skill) %>%
      mutate(shuffle = i)
  })
}

cl <- makeCluster(CORES, type = "PSOCK")
REPO <- getwd()
clusterExport(cl, "REPO")
invisible(clusterEvalQ(cl, {
  setwd(REPO)
  suppressMessages({
    library(tidyverse)
    library(ranger)
    library(mgcv)
  })
  source("scripts/functions.R")
}))
clusterExport(cl, c("TT", "TM", "NEED", "predict_one", "one_shuffle"))
null <- bind_rows(parLapplyLB(cl, seq_len(N_SHUFFLE), one_shuffle))
stopCluster(cl)

res <- obs %>%
  rename(observed = skill) %>%
  inner_join(null, by = c("part", "model")) %>%
  group_by(part, model, observed) %>%
  summarise(
    n_shuffles = n(),
    null_mean = mean(skill),
    p = mean(skill >= observed),
    .groups = "drop"
  )
stopifnot(nrow(res) == nrow(obs), all(res$n_shuffles == N_SHUFFLE))
saveRDS(res, "data/randomization_test_calibrated.rds")
