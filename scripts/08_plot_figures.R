# Paper figures 1-6, all in one script.
#
#   fig1   study area map
#   fig2   analysis workflow, as a diagram                 (a made-up example, not data)
#   fig3   skill by decomposition part: a, best model per cell; b, total biomass with refined
#          predictors (all five models; script 06)
#   fig4   spatial distribution, observed vs predicted     (total biomass, family richness),
#          and the bias of every model                     (all four responses)
#   fig5   trajectory predictions, best model per panel    (total biomass: Global, DBO 1,
#                                                           DBO 2)
#   fig6   SHAP attribution of skill and bias, RF dynamic  (total biomass)
#          and RF static in one figure
#
# Run from the project root. With no arguments every figure is drawn; arguments pick a subset:
#   Rscript scripts/08_plot_figures.R          # all six
#   Rscript scripts/08_plot_figures.R 2 4      # fig2 and fig4 only
#
# Each figure runs in its own local() scope, so no name leaks from one section to the next.
# NOTHING IS FITTED OR SCORED HERE: every number a figure shows is read from a saved table. The
# only calculations are what a plot needs (station means for fig4, axis limits). The one exception
# is fig2, a made-up example, which is built when it is drawn by toy_example() in functions.R.
# Inputs are data/dbo_env.csv (fig1) and the tables written by scripts 02-07b: each response's
# predictions, skill (with the best model per part), bias, trajectories and SHAP
# attribution, the calibrated total biomass skill (06), and the two randomization tests. The
# calculations are in scripts/functions.R.
#
# Goldfinch palette throughout: the gold ramp #E09A42 / #A26F30 / #68481F (CIE L* 69/51/33),
# off-white #F2F0EF, brown #977F5C, black ink. Family richness, a different response from the
# biomass rungs, is drawn in black where it shares a figure with them.

suppressMessages({
  library(tidyverse)
  library(sf)
  library(rnaturalearth)
  library(patchwork)
})

args <- commandArgs(trailingOnly = TRUE)
ALL <- c("1", "2", "3", "4", "5", "6")
FIGS <- if (length(args)) {
  toupper(sub("^fig", "", args, ignore.case = TRUE))
} else {
  ALL
}
if (!all(FIGS %in% ALL)) {
  stop("figures must be among 1-6")
}
want <- function(...) any(as.character(c(...)) %in% FIGS)

# figures/ is not in the repository, so a fresh copy has to make it
dir.create("figures", showWarnings = FALSE)

# The saved tables of the four single-response scripts (02-05), stacked in this order
RESPONSES <- c(
  family = "family_biomass",
  class = "class_biomass",
  total = "total_biomass",
  richness = "alpha_richness"
)
read_table <- function(what) {
  map_dfr(RESPONSES, ~ readRDS(sprintf("data/%s_%s.rds", .x, what)))
}

# Goldfinch palette: one gold ramp, gold darkened toward black in sRGB to CIE lightness
# 69 / 51 / 33, and black for family richness. One shape and one label per model.
PAL <- c(
  family = "#E09A42",
  class = "#A26F30",
  total = "#68481F",
  richness = "#000000"
)
MSHAPE <- c(
  rf_static = 15,
  rf_dynamic = 16,
  rf_svc = 17,
  gam_static = 18,
  gam_dynamic = 8
)
MLAB <- c(
  rf_static = "RF static",
  rf_dynamic = "RF dynamic",
  rf_svc = "RF decomposed",
  gam_static = "GAM static",
  gam_dynamic = "GAM dynamic"
)

# series labels, with the number of taxa scored (n_taxa in the skill tables)
rung_labels <- function(skill) {
  k <- distinct(skill, rung, n_taxa)
  nm <- c(family = "Family", class = "Class", total = "Total", richness = "Richness")
  out <- setNames(sprintf("%s (%d)", nm[k$rung], k$n_taxa), k$rung)[names(PAL)]
  out["richness"] <- "Family richness" # one series, a count of families: no taxon count
  out
}

# the best model of every fig3a cell, with its randomization-test p (NA where 07 does not test:
# cells at or below zero); stops if 07 tested other cells or other winners than the skill tables
# now mark
read_best <- function() {
  rt <- readRDS("data/randomization_test.rds")
  best <- read_table("skill") %>%
    filter(best) %>%
    left_join(select(rt, rung, part, rt_model = model, p), by = c("rung", "part"))
  tested <- best$skill > 0
  stopifnot(
    nrow(best) == 24,
    nrow(rt) == sum(tested),
    !anyNA(best$p[tested]),
    all(best$model[tested] == best$rt_model[tested])
  )
  best
}

# ==============================================================================================
# fig1  Study area map
# ==============================================================================================
#
# Study area: the 16 DBO stations and the three sampling regions.
#
# Station positions are the mean of every grab taken there (grabs at one station scatter over a
# few hundred metres), so one point per station.
#
#   DBO 1  SLIP  northern Bering, the St Lawrence Island polynya region
#   DBO 2  UTBS  Chirikov Basin, south of Bering Strait
#   DBO 3  UTN   Chukchi Sea, north of Bering Strait
#
# Projected to Alaska Albers (EPSG:3338) so the transect is not sheared across its 6 degrees of
# latitude. Coastline is Natural Earth medium scale, cropped in lon/lat BEFORE reprojection --
# reprojecting the whole world first produces polygon artefacts at high latitude -- and cropped
# well OUTSIDE the plotted extent so no crop edge is ever visible inside the panel.
#
# The north arrow is true north at its own anchor point, obtained by projecting a point half a
# degree due north of it: in Albers, north is only straight up along the central meridian.
#
# Output: figures/fig1.{png,pdf}

if (want(1)) {
  invisible(local({
    suppressMessages(sf_use_s2(FALSE))

    # Goldfinch palette, as fig3: the regions take the gold ramp south to north (CIE L* 69/51/33);
    # sea is the palette's off-white, land its brown at 40% flattened onto white, ink is black.
    COLR <- c("DBO 1" = "#E09A42", "DBO 2" = "#A26F30", "DBO 3" = "#68481F")
    SEA <- "#F2F0EF"
    LAND <- "#D5CCBE"
    BROWN <- "#977F5C"
    CRS_AA <- 3338

    stn <- read_csv("data/dbo_env.csv", show_col_types = FALSE) %>%
      group_by(StationNme, DBOreg) %>%
      summarise(
        Latitude = mean(Latitude),
        Longitude = mean(Longitude),
        .groups = "drop"
      ) %>%
      mutate(region = paste("DBO", DBOreg))
    stopifnot(nrow(stn) == 16)

    ll <- function(lon, lat) {
      st_as_sf(
        tibble(lon = lon, lat = lat),
        coords = c("lon", "lat"),
        crs = 4326
      ) %>%
        st_transform(CRS_AA)
    }
    xy <- function(x) as.data.frame(st_coordinates(x))

    pts <- st_as_sf(stn, coords = c("Longitude", "Latitude"), crs = 4326) %>%
      st_transform(CRS_AA)
    # The Chukotka peninsula straddles the dateline -- its eastern tip is near 170 W but the body of
    # it lies at POSITIVE longitudes -- so any longitude crop amputates it and the closed polygon
    # reads as an island. Crop on LATITUDE only, which is dateline-safe.
    #
    # Even then the crop box has edges at +/-180 and the polygon OUTLINE is drawn along them,
    # leaving a diagonal seam across the Chukotka landmass in Albers. So the polygon supplies the
    # FILL ONLY (colour = NA) and the outline comes from the coastline linework, which has no such
    # edge: cutting a line at the dateline simply ends it, it does not draw anything.
    # st_crop's notes on planar lon/lat geometry and constant attributes are expected here
    land <- suppressMessages(suppressWarnings(st_crop(
      ne_countries(scale = "medium", returnclass = "sf"),
      st_bbox(c(xmin = -180, xmax = 180, ymin = 0, ymax = 89.5), crs = 4326)
    ))) %>%
      st_transform(CRS_AA)
    coast <- ne_coastline(scale = "medium", returnclass = "sf") %>%
      st_transform(CRS_AA)

    bb <- as.numeric(st_bbox(pts))
    lim <- c(bb[1] - 70e3, bb[3] + 150e3, bb[2] - 95e3, bb[4] + 95e3)

    hull <- pts %>%
      group_by(region) %>%
      summarise(do_union = TRUE) %>%
      st_convex_hull() %>%
      st_buffer(20e3)

    lab <- bind_cols(
      tibble(
        txt = c("ALASKA", "CHUKOTKA", "St Lawrence I."),
        face = c("bold", "bold", "italic")
      ),
      xy(ll(c(-165.3, -174.0, -170.3), c(64.9, 65.6, 63.4)))
    )

    # The three regions are named on the map instead of in a legend, in their own colour. Each
    # label sits the SAME distance from its hull's edge: the hull is buffered by LAB_GAP and the
    # point on that buffer furthest along the chosen direction is taken, which is exactly LAB_GAP
    # from the boundary regardless of how big or oddly shaped the hull is.
    LAB_GAP <- 42e3
    DIRS <- list(
      `DBO 1` = c(1, -0.5),
      `DBO 2` = c(0.9, -1),
      `DBO 3` = c(1, -0.55)
    )
    lab_pos <- function(h, u) {
      u <- u / sqrt(sum(u^2))
      cn <- st_coordinates(st_centroid(st_geometry(h)))[1, 1:2]
      co <- st_coordinates(st_boundary(st_buffer(st_geometry(h), LAB_GAP)))[,
        1:2
      ]
      co[which.max((co[, 1] - cn[1]) * u[1] + (co[, 2] - cn[2]) * u[2]), ]
    }
    reg <- map_dfr(names(COLR), function(r) {
      v <- lab_pos(filter(hull, region == r), DIRS[[r]])
      tibble(region = r, X = v[1], Y = v[2])
    })

    # Scale bar, anchored by panel fraction. Coordinates are Albers metres, so a bar of a given
    # length in metres is true at the projection's standard parallels and near enough elsewhere
    # over an 835 km frame.
    SB_KM <- 200
    sb_x <- lim[1] + 0.48 * diff(lim[1:2])
    sb_y <- lim[3] + 0.035 * diff(lim[3:4])
    sb_t <- diff(lim[3:4]) * 0.012 # tick half-height

    g <- ggplot() +
      geom_sf(data = land, fill = LAND, colour = NA) +
      geom_sf(data = coast, colour = BROWN, linewidth = 0.25) +
      # a light fill plus a thin outline in the region's colour: the darker ramp steps at a fill
      # alone come out the same tan as the land and read as islands
      geom_sf(
        data = hull,
        aes(fill = region, colour = region),
        alpha = 0.10,
        linewidth = 0.4,
        show.legend = FALSE
      ) +
      geom_sf(data = pts, aes(colour = region), size = 3) +
      geom_text(
        data = lab,
        aes(X, Y, label = txt, fontface = face),
        size = 2.9,
        colour = "#6E5D45"
      ) +
      geom_text(
        data = reg,
        aes(X, Y, label = region, colour = region),
        size = 3.6,
        fontface = 2,
        show.legend = FALSE
      ) +
      ggrepel::geom_text_repel(
        data = bind_cols(stn, xy(pts)),
        aes(X, Y, label = StationNme),
        size = 2.5,
        colour = "black",
        # sea-coloured halo, so hull outlines break around the text
        bg.colour = SEA,
        bg.r = 0.18,
        max.overlaps = Inf,
        seed = 1,
        point.padding = 0.35,
        box.padding = 0.4,
        min.segment.length = 0.15,
        segment.colour = BROWN,
        segment.size = 0.3
      ) +
      annotate(
        "segment",
        x = sb_x,
        xend = sb_x + SB_KM * 1e3,
        y = sb_y,
        yend = sb_y,
        colour = "black",
        linewidth = 0.7
      ) +
      annotate(
        "segment",
        x = c(sb_x, sb_x + SB_KM * 1e3),
        xend = c(sb_x, sb_x + SB_KM * 1e3),
        y = sb_y - sb_t,
        yend = sb_y + sb_t,
        colour = "black",
        linewidth = 0.7
      ) +
      annotate(
        "text",
        x = sb_x + SB_KM * 1e3 / 2,
        y = sb_y,
        label = paste(SB_KM, "km"),
        vjust = -0.7,
        size = 3,
        colour = "black"
      ) +
      coord_sf(xlim = lim[1:2], ylim = lim[3:4], expand = FALSE) +
      # 180 is omitted deliberately: in Albers that meridian cuts diagonally across the upper
      # left of the panel and reads as a seam through the Chukotka landmass
      scale_x_continuous(breaks = seq(-176, -164, 4)) +
      scale_y_continuous(breaks = seq(60, 70, 2)) +
      scale_colour_manual(values = COLR, name = NULL) +
      scale_fill_manual(values = COLR, guide = "none") +
      labs(x = NULL, y = NULL) +
      theme_bw(base_size = 10) +
      theme(
        panel.grid = element_line(colour = "#E2DDD7", linewidth = 0.25),
        panel.background = element_rect(fill = SEA),
        axis.text = element_text(size = 8, colour = "grey30"),
        legend.position = "none",
        plot.margin = margin(2, 3, 2, 2)
      )

    # ---- locator inset: the same projection, five times the extent, with the main panel boxed ---
    ctr <- c(mean(lim[1:2]), mean(lim[3:4]))
    Z <- 9
    ilim <- c(
      ctr[1] + c(-1, 1) * Z * diff(lim[1:2]) / 2,
      ctr[2] + c(-1, 1) * Z * diff(lim[3:4]) / 2
    )
    box <- st_as_sfc(st_bbox(
      c(xmin = lim[1], xmax = lim[2], ymin = lim[3], ymax = lim[4]),
      crs = CRS_AA
    ))

    ins <- ggplot() +
      geom_sf(data = land, fill = LAND, colour = NA) +
      geom_sf(data = coast, colour = BROWN, linewidth = 0.15) +
      geom_sf(data = box, fill = NA, colour = "grey15", linewidth = 0.5) +
      coord_sf(xlim = ilim[1:2], ylim = ilim[3:4], expand = FALSE) +
      theme_void() +
      theme(
        panel.background = element_rect(fill = SEA, colour = NA),
        panel.border = element_rect(
          fill = NA,
          colour = "black",
          linewidth = 0.7
        ),
        plot.margin = margin(0, 0, 0, 0)
      )

    g <- g +
      inset_element(
        ins,
        left = 0.004,
        bottom = 0.70,
        right = 0.304,
        top = 0.996,
        align_to = "panel"
      )

    ggsave(
      "figures/fig1.png",
      g,
      width = 138,
      height = 145,
      units = "mm",
      dpi = 300
    )
    ggsave("figures/fig1.pdf", g, width = 138, height = 145, units = "mm")
  }))
}

# ==============================================================================================
# fig2  Analysis workflow
# ==============================================================================================
#
# A methods diagram, ON A MADE-UP EXAMPLE, NOT DATA: nine stations, three in each of three
# regions (toy_example() in functions.R). Four steps, read top to bottom:
#
#   1  Data. Time series at every station, ecological responses (gold) and environmental variables
#      (brown), split into training and test years. Four stations are drawn, one row each.
#   2  Models and predictions. The five models, with fig3's symbols and the environmental values
#      each one uses in training and test years, and what they all return: one value for every
#      station in every test year, drawn as a station x year grid.
#   3  Prediction decomposition. The same grid as the sum of its four parts. The text under each
#      grid says how the part is taken from the residuals of the one before it.
#   4  SHAP decomposition. The SHAP values of each variable are a station x year grid too, split
#      into the same four parts, in the same columns. The bars are each variable's contribution to
#      the prediction skill of the part above them.
#
# ONE COLOUR SCALE FOR EVERY GRID, gold for high and brown for low. Values are raised to the power
# 0.6, sign kept, so that the small parts stay visible: the shades are not proportional to the
# values.
#
# The whole figure is drawn on one canvas, with coordinates in mm from the bottom left corner.
#
# Output: figures/fig2.{png,pdf}

if (want(2)) {
  invisible(local({
    source("scripts/functions.R", local = TRUE)
    ex <- toy_example()

    # ---- look -------------------------------------------------------------------
    W <- 180
    H <- 230
    GOLD <- "#E09A42"
    DARK <- "#68481F"
    MID <- "#F2F0EF"
    INK <- "grey15"
    SUB <- "grey25"
    PALE <- "grey40"

    # text, with its size in points
    txt <- function(
      x,
      y,
      label,
      size = 8.8,
      colour = SUB,
      face = "plain",
      hjust = 0,
      vjust = 1,
      angle = 0
    ) {
      annotate(
        "text",
        x = x,
        y = y,
        label = label,
        size = size / .pt,
        colour = colour,
        fontface = face,
        hjust = hjust,
        vjust = vjust,
        angle = angle,
        lineheight = 0.95
      )
    }
    step_title <- function(y, label) txt(4, y, label, 10, "black", "bold")
    arr <- function(x, y, xend, yend) {
      annotate(
        "segment",
        x = x,
        y = y,
        xend = xend,
        yend = yend,
        colour = "grey55",
        linewidth = 0.5,
        arrow = arrow(length = unit(1.6, "mm"), type = "closed")
      )
    }

    # one station x year grid with its lower left corner at (x0, y0): station 1 at the top, and a
    # gap between the regions
    RG <- 0.35 # the gap, in rows
    ROWS <- 9 + 2 * RG
    tiles <- function(what, part, x0, y0, w, h) {
      ex$grids %>%
        filter(what == !!what, part == !!part) %>%
        mutate(
          xmin = x0 + (year - 1) * w / 7,
          xmax = x0 + year * w / 7,
          ymax = y0 + h - (station - 1 + (region - 1) * RG) * h / ROWS,
          ymin = y0 + h - (station + (region - 1) * RG) * h / ROWS
        )
    }

    # ---- 1 Data -----------------------------------------------------------------
    PY <- 176 # the foot, height and width of the two panels
    PH <- 25
    PW <- 68
    SLOT <- c("1" = 1, "2" = 2, "3" = 3, "9" = 5) # the row of each station; row 4 is the dots
    panel <- function(kind, x, head, vars, col) {
      x0 <- x + 14 # the station names stand left of the series
      bound <- x0 + 2 + 8.5 / 15 * (PW - 4) # between the training and the test years
      mid <- function(slot) PY + PH - (slot - 0.5) * PH / 5
      d <- ex$series %>%
        filter(kind == !!kind) %>%
        mutate(
          xx = x0 + 2 + (t - 1) / 15 * (PW - 4),
          yy = mid(SLOT[as.character(station)]) + v / max(abs(v)) * 2.3
        )
      list(
        txt(x, 209.5, head, 8.8, INK, "bold"),
        txt(x, 205.6, vars, 8, PALE),
        annotate("rect", xmin = bound, xmax = x0 + PW, ymin = PY, ymax = PY + PH, fill = MID),
        geom_line(data = d, aes(xx, yy, group = station), colour = col, linewidth = 0.6),
        geom_point(data = d, aes(xx, yy), colour = col, size = 0.8),
        annotate(
          "segment",
          x = bound,
          xend = bound,
          y = PY,
          yend = PY + PH,
          linetype = "22",
          colour = "grey45",
          linewidth = 0.5
        ),
        annotate(
          "segment",
          x = x0,
          xend = x0 + PW,
          y = PY,
          yend = PY,
          colour = "grey70",
          linewidth = 0.3
        ),
        txt(x, mid(SLOT), paste("Station", names(SLOT)), 8, INK, vjust = 0.5),
        # stations 4 to 8 are not drawn
        annotate("point", x = x + 6, y = mid(4) + c(-1.2, 0, 1.2), size = 0.5, colour = INK),
        txt((x0 + bound) / 2, PY - 1.2, "training years", 8, PALE, hjust = 0.5),
        txt((bound + x0 + PW) / 2, PY - 1.2, "test years", 8, PALE, hjust = 0.5)
      )
    }
    g <- ggplot() +
      txt(4, H - 2, "Analysis workflow", 13, "black", "bold") +
      step_title(219.5, "1  Data") +
      txt(4, 215, "Time series at every station, split into training years and test years") +
      panel(
        "response",
        4,
        "Ecological responses",
        "family, class and total biomass; family richness",
        GOLD
      ) +
      panel(
        "environment",
        94,
        "Environmental variables",
        "temperature, salinity, chlorophyll, nutrients, sediment, sea ice",
        DARK
      ) +
      arr(90, 171, 90, 166.5)

    # ---- 2 Models and predictions -------------------------------------------------
    STATIC <- c("station means", "annual values")
    DYNAMIC <- c("annual values", "annual values")
    PARTS4 <- c("decomposed values", "decomposed values")
    uses <- rbind(
      rf_static = STATIC,
      rf_dynamic = DYNAMIC,
      rf_svc = PARTS4,
      gam_static = STATIC,
      gam_dynamic = DYNAMIC
    )
    my <- 143.5 - (0:4) * 5 # the five models' lines
    GX <- 124 # the predictions' grid
    GY <- 124.5
    G2W <- 34
    G2H <- 25
    t2 <- tiles("Predictions", "total", GX, GY, G2W, G2H)
    one <- filter(t2, station == 5, year == 5) # the cell marked as one station-year
    oy <- (one$ymin + one$ymax) / 2
    g <- g +
      step_title(164.5, "2  Models and predictions") +
      txt(
        4,
        160,
        "Five models are fitted to the training years and predict every station in every test year"
      ) +
      txt(35, 153.7, "environment in\ntraining years", 8, PALE) +
      txt(66, 153.7, "environment in\ntest years", 8, PALE) +
      annotate("point", x = 5.5, y = my, shape = MSHAPE[rownames(uses)], size = 2.4) +
      txt(9, my, MLAB[rownames(uses)], 8.8, INK, vjust = 0.5) +
      txt(35, my, uses[, 1], 8.5, vjust = 0.5) +
      txt(66, my, uses[, 2], 8.5, vjust = 0.5) +
      arr(95.5, 133.5, 102.5, 133.5) +
      txt(GX, 154.5, "Spatiotemporal predictions", 8.8, INK, "bold") +
      txt(106.5, GY + G2H / 2, "stations", 8, PALE, hjust = 0.5, vjust = 0.5, angle = 90) +
      txt(
        GX - 1.5,
        GY + G2H - (c(1.5, 4.5, 7.5) + (0:2) * RG) * G2H / ROWS,
        paste("Region", 1:3),
        8,
        PALE,
        hjust = 1,
        vjust = 0.5
      ) +
      txt(GX + G2W / 2, GY - 1.2, "test years", 8, PALE, hjust = 0.5) +
      arr(90, 118, 90, 113.5)

    # ---- 3 Prediction decomposition ---------------------------------------------------
    # steps 3 and 4 share five columns: the whole, then its four parts
    COLS <- c(total = 22, spatial = 54, global = 86, regional = 118, station = 150)
    GW <- 25 # the width and height of their grids
    GH <- 13
    Y3 <- 80.5 # the foot of step 3's grids
    grid_row <- function(what, y) {
      imap_dfr(COLS, function(x, part) tiles(what, part, x, y, GW, GH))
    }
    heads <- function(first, y) {
      txt(
        COLS + GW / 2,
        y,
        c(
          first,
          "Spatial distribution",
          "Global trajectory",
          "Regional trajectory",
          "Station trajectory"
        ),
        8.3,
        INK,
        "bold",
        hjust = 0.5,
        vjust = 0
      )
    }
    signs <- function(y) {
      txt(
        COLS[1:4] + GW + 3.5,
        y + GH / 2,
        c("=", "+", "+", "+"),
        12,
        hjust = 0.5,
        vjust = 0.5
      )
    }
    g <- g +
      step_title(112, "3  Prediction decomposition") +
      txt(
        4,
        107.5,
        paste0(
          "Predictions and observations are split into the same four parts, each taken from the ",
          "residuals of the one\nbefore it. Prediction skill is calculated for each part"
        )
      ) +
      heads("Predictions", Y3 + GH + 1.3) +
      signs(Y3) +
      txt(
        COLS + GW / 2,
        Y3 - 1.2,
        c(
          "Remove the\ngrand mean",
          "Average each station\nover its years",
          "Remove the station\nmeans, then average all\nstations in each year",
          "Remove the global\ntrajectory, then average\neach region in each year",
          "Spatiotemporal\nresiduals at the\nstation level"
        ),
        7.5,
        PALE,
        hjust = 0.5
      ) +
      arr(90, 69.5, 90, 65)

    # ---- 4 SHAP decomposition -------------------------------------------------------
    VARS <- c("Variable 1", "Variable 2")
    Y4 <- c(32.5, 17) # the foot of each variable's grids
    BY <- c(8.8, 5) # the height of each variable's bar
    zero <- COLS[-1] + 3.5 # the zero line of each part's bars
    UNIT <- GW / 1.15 # mm per unit of skill
    bars <- ex$contrib %>%
      mutate(
        x = zero[part],
        xend = x + contrib * UNIT,
        y = BY[match(var, VARS)],
        col = ifelse(contrib > 0, GOLD, DARK)
      )
    g <- g +
      step_title(63.5, "4  Shapley additive explanations (SHAP) decomposition") +
      txt(
        4,
        59,
        paste0(
          "Each prediction is also a baseline plus one SHAP value per variable. Each variable's ",
          "SHAP values are split into\nthe same four parts, which gives its contribution to the ",
          "prediction skill of each part"
        )
      ) +
      heads("SHAP values", Y4[1] + GH + 1.3) +
      txt(19.5, Y4 + GH / 2, VARS, 8.3, INK, "bold", hjust = 1, vjust = 0.5) +
      signs(Y4[1]) +
      signs(Y4[2]) +
      map(zero, function(x) arr(x, Y4[2] - 1, x, Y4[2] - 5)) +
      annotate(
        "rect",
        xmin = pmin(bars$x, bars$xend),
        xmax = pmax(bars$x, bars$xend),
        ymin = bars$y - 1.5,
        ymax = bars$y + 1.5,
        fill = bars$col
      ) +
      annotate(
        "segment",
        x = zero,
        xend = zero,
        y = BY[2] - 2.2,
        yend = BY[1] + 2.2,
        linewidth = 0.4
      ) +
      txt(51, BY, VARS, 8, hjust = 1, vjust = 0.5) +
      txt(4, mean(BY), "Contribution to\nprediction skill", 8.3, INK, "bold", vjust = 0.5)

    # ---- the grids, their colour key and the marked cell ------------------------------------
    all <- bind_rows(
      t2,
      grid_row("Predictions", Y3),
      grid_row(VARS[1], Y4[1]),
      grid_row(VARS[2], Y4[2])
    ) %>%
      mutate(shade = sign(v) * abs(v)^0.6)
    M <- max(abs(all$shade))
    KY <- 117
    key <- tibble(
      shade = seq(-M, M, length.out = 9),
      xmin = GX + G2W / 2 - 9 + 0:8 * 2,
      xmax = xmin + 2
    )
    g <- g +
      geom_rect(
        data = all,
        aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = shade),
        colour = "white",
        linewidth = 0.25
      ) +
      geom_rect(
        data = key,
        aes(xmin = xmin, xmax = xmax, ymin = KY - 1.2, ymax = KY + 1.2, fill = shade)
      ) +
      txt(min(key$xmin) - 1.5, KY, "low biomass", 8, PALE, hjust = 1, vjust = 0.5) +
      txt(max(key$xmax) + 1.5, KY, "high biomass", 8, PALE, vjust = 0.5) +
      scale_fill_gradient2(
        low = DARK,
        mid = MID,
        high = GOLD,
        limits = c(-M, M),
        guide = "none"
      ) +
      geom_rect(
        data = one,
        aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
        fill = NA,
        colour = "black",
        linewidth = 0.6
      ) +
      annotate(
        "segment",
        x = one$xmax,
        xend = GX + G2W + 2,
        y = oy,
        yend = oy,
        linewidth = 0.35
      ) +
      txt(GX + G2W + 3, oy, "one\nstation-year", 8, INK, vjust = 0.5) +
      coord_fixed(xlim = c(0, W), ylim = c(0, H), expand = FALSE, clip = "off") +
      theme_void()
    ggsave("figures/fig2.png", g, width = W, height = H, units = "mm", dpi = 300, bg = "white")
    ggsave("figures/fig2.pdf", g, width = W, height = H, units = "mm")
  }))
}

# ==============================================================================================
# fig3  Skill by decomposition part: best model per cell (a), refined predictors (b)
# ==============================================================================================
#
# Main figure for the manuscript. Two rows, a and b, with the same three panels.
#
# ROW a. For each cell -- one component, one region or aggregate, one series -- this reports the
# skill of the BEST-PERFORMING model among the five fitted by scripts 02-05: three random forests
# (static, dynamic, decomposed + Lat/Long) and two hierarchical GAMs (static, dynamic). Which
# model wins varies by cell.
#
# FOUR SERIES: the three biomass rungs (family / class / total) and family richness. Richness
# is a different response, not a fourth aggregation rung, so it takes black, off the gold ramp:
# the palette's brown (#977F5C, L* 55) sits too close to the class rung (#A26F30, L* 51) to be
# told apart at point size.
#
# TWO ENCODINGS ON EACH POINT. Colour is the series; SHAPE is the model that won that cell, so
# the reader can see at a glance which model class carries which part of the decomposition
# without the numbers being split across figures.
#
# NO OFF-SCALE CUT-OFF. Every point is drawn at its true value. The axis runs from -0.15, or the
# next 0.05 below the lowest cell if that is lower, to the next 0.05 above the highest.
#
# Row a reads the skill tables of scripts 02-05, where the best model of each part is marked,
# and the randomization test of 07.
#
# Every part is a piece of the same four-way decomposition (station -> year -> region:year ->
# residual; four_parts() in functions.R).
#
# THREE PANELS in each row:
#
#   Spatial distribution          the station effect, pooled over the whole network.
#   Global and regional           the network-wide year effect (leftmost), then each
#     trajectory                  region's departure from it.
#   Station trajectory            what is left at one station in one year, pooled.
#
# ONLY THE REGIONAL TRAJECTORY IS SPLIT BY REGION. The spatial distribution and the station
# trajectory are network-wide quantities here; earlier versions split the first into its
# between- and within-region parts and the second by region, which added eight points without
# adding a distinction the argument uses.
#
# WHAT THIS FIGURE DOES NOT SHOW is the level itself. Every component is a deviation from a
# taxon's grand mean, so a model that is uniformly too low scores the same as one that is
# not. That piece is the bias row of fig4, and the two together account for the whole of
# the squared error:
#
#   SSE_total = n * bias^2 + SSE_spatial + SSE_global + SSE_regional + SSE_station
#
# TRAIN/TEST ONLY. LOSO has been retired from the workflow.
#
# SIGNIFICANCE (row a). scripts/07_randomization_test.R tests each cell with skill above zero
# against its winning model refitted on training data whose response was shuffled among the
# training rows of each taxon (1000 shuffles). Only cells with p < 0.05 are drawn at full
# strength. Everything else is faded: the cells that are not significant and the cells at or below
# zero, which are not tested. The fading has no legend; the caption explains it. The winners 07
# tested must be the winners the skill tables mark (read_best()).
#
# ROW b. Total biomass with refined predictors: the five models of 04 with four variables
# removed (06). Every model rather than only the best, in total biomass's colour, with shape the
# model. THE AXIS IS CUT at CUT (-0.2): a model below it is drawn at the cut, its stem broken
# just above the cut (a gap with a break mark), and its true value printed beneath. 07b tests
# every value above zero against the same model refitted on training data whose response was
# shuffled (1000 shuffles), as 07 does for row a; values with p < 0.05 are drawn at full
# strength and the rest, and every value at or below zero (not tested), are faded. Reads the
# skill table of 06 and the randomization test of 07b.
#
# Output: figures/fig3.{png,pdf}

if (want(3)) {
  invisible(local({
    GROUND <- "#F2F0EF" # the ground under negative skill
    LAB <- c(
      ab = "All regions",
      tr_global = "Global",
      tr_1 = "DBO 1",
      tr_2 = "DBO 2",
      tr_3 = "DBO 3",
      st = "All regions"
    )
    # One shared level order across panels, with the two aggregate categories ahead of the
    # regions. free_x drops the unused levels in each panel, so the single-category panels show
    # just "All regions" and "Global" sits leftmost in the trajectory panel.
    XLEV <- c("All regions", "Global", "DBO 1", "DBO 2", "DBO 3")
    # the panel titles, the same in both rows
    TTL <- c(
      ab = "Spatial\ndistribution",
      tr = "Global and regional trajectory",
      st = "Station\ntrajectory"
    )
    # what the two rows share: panels, axis, legend and type
    look <- function(title) {
      list(
        facet_grid(. ~ panel, scales = "free_x", space = "free_x"),
        scale_shape_manual(values = setNames(as.integer(MSHAPE), MLAB), name = "Model"),
        scale_y_continuous(breaks = seq(-1, 1, 0.1), labels = function(z) {
          sprintf("%.1f", z)
        }),
        labs(x = NULL, y = "Skill  (1 - SSE / SS)", title = title),
        theme_bw(base_size = 10),
        theme(
          panel.grid.minor = element_blank(),
          panel.grid.major.x = element_blank(),
          panel.border = element_rect(colour = "grey55", linewidth = 0.4),
          strip.background = element_blank(),
          strip.text = element_text(
            size = 9,
            face = "bold",
            hjust = 0,
            vjust = 1,
            lineheight = 0.95
          ),
          axis.text.y = element_text(size = 8),
          axis.text.x = element_text(size = 8, colour = "grey15"),
          legend.key.size = unit(3.8, "mm"),
          legend.margin = margin(0, 0, 0, 0),
          legend.text = element_text(size = 8),
          legend.title = element_text(size = 8.5),
          plot.title = element_text(size = 10.5, face = "bold"),
          plot.title.position = "plot"
        )
      )
    }
    # ---- row a: every response, best model per cell ---------------------------------------
    top <- local({
      PT <- 3.6
      FLOOR <- -0.15
      RUNG_LAB <- rung_labels(read_table("skill"))
      COLS <- setNames(as.character(PAL[names(RUNG_LAB)]), RUNG_LAB)
      SIGLAB <- c("p < 0.05", "not significant or not tested")
      d <- read_best() %>%
        mutate(
          sig = factor(ifelse(!is.na(p) & p < 0.05, SIGLAB[1], SIGLAB[2]), SIGLAB),
          panel = factor(TTL[str_sub(part, 1, 2)], TTL),
          x = factor(LAB[part], XLEV),
          rung = factor(RUNG_LAB[rung], RUNG_LAB),
          mshape = factor(MLAB[model], MLAB)
        )
      stopifnot(!any(is.na(d$panel)), !any(is.na(d$x)), !any(is.na(d$rung)))

      # the axis follows the data to the next 0.05 at both ends, never above -0.15 at the bottom
      TOP <- ceiling(max(d$skill) * 20) / 20
      BOT <- min(FLOOR, floor(min(d$skill) * 20) / 20)
      dodge <- position_dodge(width = 0.68, preserve = "single")
      ggplot(d, aes(x, skill, colour = rung, group = rung, shape = mshape, alpha = sig)) +
        # negative skill (worse than the observed mean) sits on a light grey ground
        annotate(
          "rect",
          xmin = -Inf,
          xmax = Inf,
          ymin = -Inf,
          ymax = 0,
          fill = GROUND,
          colour = NA
        ) +
        geom_hline(yintercept = 0, colour = "black", linewidth = 0.45) +
        geom_linerange(
          aes(ymin = 0, ymax = skill),
          position = dodge,
          linewidth = 1.1,
          show.legend = FALSE
        ) +
        geom_point(size = PT, position = dodge) +
        scale_colour_manual(values = COLS, name = NULL) +
        scale_alpha_manual(values = setNames(c(1, 0.28), SIGLAB), guide = "none") +
        coord_cartesian(ylim = c(BOT, TOP)) +
        # the series legend sits inside the trajectory panel, in the empty space above DBO 2 and
        # DBO 3
        guides(
          colour = guide_legend(
            override.aes = list(size = 3.4, shape = 16),
            order = 1,
            position = "inside",
            ncol = 1
          ),
          shape = "none" # one model legend for both rows, under row b
        ) +
        look("a  Prediction skill, best model per cell") +
        theme(
          legend.position.inside = c(0.80, 0.97),
          legend.justification.inside = c(1, 1),
          legend.background = element_rect(fill = alpha("white", 0.9), colour = NA)
        )
    })

    # ---- row b: total biomass with refined predictors, every model -------------------------
    bottom <- local({
      CUT <- -0.2
      COL <- PAL[["total"]] # total biomass, as in row a
      acc <- readRDS("data/total_biomass_calibrated_skill.rds")
      rt <- readRDS("data/randomization_test_calibrated.rds")
      acc <- left_join(acc, select(rt, part, model, p), by = c("part", "model"))
      stopifnot(!anyNA(acc$p[acc$skill > 0]), sum(!is.na(acc$p)) == nrow(rt))
      d <- acc %>%
        mutate(
          panel = factor(TTL[str_sub(part, 1, 2)], TTL),
          x = factor(LAB[part], XLEV),
          mshape = factor(MLAB[model], MLAB),
          off = skill < CUT,
          y = pmax(skill, CUT),
          lab = ifelse(off, sprintf("%.2f", skill), NA_character_),
          a = ifelse(!is.na(p) & p < 0.05, 1, 0.28)
        )
      # the next 0.05 above the highest point, with room for its marker
      TOP <- ceiling((max(d$skill) + 0.02) * 20) / 20
      GAP <- c(CUT + 0.022, CUT + 0.048) # where a cut stem is broken
      dodge <- position_dodge(width = 0.75)

      ggplot(d, aes(x, y, group = mshape, shape = mshape)) +
        annotate(
          "rect",
          xmin = -Inf,
          xmax = Inf,
          ymin = -Inf,
          ymax = 0,
          fill = GROUND,
          colour = NA
        ) +
        geom_hline(yintercept = 0, colour = "black", linewidth = 0.45) +
        geom_linerange(
          aes(ymin = 0, ymax = y, alpha = a),
          position = dodge,
          linewidth = 1.1,
          colour = COL,
          show.legend = FALSE
        ) +
        # the break: a gap in the stem in the ground colour, and a slanted double stroke across
        # it. Drawn from the full table (NA where a stem is not cut) so the dodge matches the
        # stems.
        geom_linerange(
          aes(ymin = ifelse(off, GAP[1], NA), ymax = ifelse(off, GAP[2], NA)),
          position = dodge,
          linewidth = 2.6,
          colour = GROUND,
          na.rm = TRUE,
          show.legend = FALSE
        ) +
        geom_text(
          aes(y = mean(GAP), label = ifelse(off, "=", NA), alpha = a),
          angle = 30,
          size = 4.6,
          colour = COL,
          position = dodge,
          na.rm = TRUE,
          show.legend = FALSE
        ) +
        geom_point(aes(alpha = a), size = 3.2, position = dodge, colour = COL) +
        geom_text(
          aes(y = CUT - 0.015, label = lab, alpha = a),
          position = dodge,
          size = 2.4,
          colour = "grey15",
          angle = 90,
          hjust = 1,
          na.rm = TRUE,
          show.legend = FALSE
        ) +
        scale_alpha_identity() +
        # no padding above and below (top, right, bottom, left), so the cut values sit at the
        # foot; the x axis keeps it, so the panels line up with row a's
        coord_cartesian(ylim = c(CUT - 0.1, TOP), expand = c(FALSE, TRUE, FALSE, TRUE)) +
        guides(
          shape = guide_legend(
            override.aes = list(colour = "black", size = 2.6, alpha = 1),
            nrow = 1
          )
        ) +
        look("b  Potential prediction skill of total biomass with refined predictors") +
        theme(legend.position = "bottom")
    })

    g <- top / bottom
    ggsave(
      "figures/fig3.png",
      g,
      width = 175,
      height = 205,
      units = "mm",
      dpi = 300
    )
    ggsave("figures/fig3.pdf", g, width = 175, height = 205, units = "mm")
  }))
}

# ==============================================================================================
# fig4  Spatial distribution, observed against predicted, and bias
# ==============================================================================================
#
# Two rows: the spatial distribution of total biomass and family richness, and the bias of
# every model.
#
# TOP ROW. The spatial-distribution cells of fig3 as scatters, for the two single-series
# responses: total biomass and family richness. Each panel shows the model that wins that
# response's spatial-distribution cell in fig3 (best in the skill tables of 04 and 05).
#
# One point per station: its mean over the test years (2013-2019), observed against predicted.
# That IS the spatial distribution component -- the decomposition takes the station effect as
# fitted(lm(v ~ station)), the station mean, centred on the grand mean. Plotting uncentred means
# shifts both axes by the same constant. Total biomass is on the fourth-root scale the model is
# fitted on. The dashed line is 1:1. Panel titles carry that cell's skill, read from the skill
# tables. Regions take fig1's colours: the gold ramp south to north.
#
# BOTTOM ROW. The bias of every model, for all four responses.
#
# The level error: the one piece of the squared error that fig3 cannot show.
#
# Every component in fig3 is a deviation from a taxon's grand mean, so a model that is uniformly
# too low scores exactly as well as one that is not. The level itself is the fifth term of the
# same partition, and it is the bias:
#
#   SSE_total = n * bias^2 + SSE_spatial + SSE_global + SSE_regional + SSE_station
#
# That identity is checked taxon by taxon in bias_of() (functions.R). Between this row and fig3
# the whole of the squared error is therefore accounted for.
#
#   bias = mean(predicted) - mean(observed), on the scale the model is fitted on
#          negative = the model predicts less than was observed
#
# PLOTTED AS PERCENT OF THE OBSERVED MEAN, so series with very different levels sit on one
# scale:
#
#   bias % = 100 * (mean predicted - mean observed) / mean observed
#
# pooled over a rung's taxa as a ratio of sums (n-weighted bias over n-weighted observed
# mean), so a rare taxon with a near-zero mean cannot inflate it. For the biomass rungs both
# means are on the fourth-root scale the models are fitted on; family richness is modelled
# untransformed, so its percentage is a percentage of the family count itself.
#
# ALL FIVE MODELS ARE SHOWN, not the best one per cell as in fig3. Bias has no
# "best" in the skill sense -- a model can be unbiased and useless -- so the figure reports
# the level error of each model class directly. Colour is the series (the three biomass rungs,
# and family richness in black, as in fig3) and the point shapes match fig3's model
# shapes, so the two read together.
#
#
# Reads the predictions and skill tables of scripts 04 and 05 (top row) and the bias tables of
# scripts 02-05 (bottom row; bias_of() in functions.R).
#
# TRAIN/TEST ONLY: 9 training years (2000, 2001, 2003-2007, 2011-2012), 7 test years (2013-2019).
#
# Output: figures/fig4.{png,pdf}

if (want(4)) {
  invisible(local({
    # ---- top row: spatial distribution ---------------------------------------------
    COLR <- c("DBO 1" = "#E09A42", "DBO 2" = "#A26F30", "DBO 3" = "#68481F") # as fig1
    PANELS <- list(
      list(
        rung = "total",
        title = "Total biomass",
        what = "mean total biomass"
      ),
      list(
        rung = "richness",
        title = "Family richness",
        what = "mean family richness"
      )
    )

    preds <- read_table("preds") %>% filter(holdout == "Train/test")
    # each panel shows the model that wins the spatial-distribution cell in fig3
    best <- read_table("skill") %>% filter(best, part == "ab")

    panel <- function(P) {
      w <- filter(best, rung == P$rung)
      p <- filter(preds, rung == P$rung, model == w$model)
      stopifnot(nrow(w) == 1, n_distinct(p$taxon) == 1)
      sk <- w$skill
      # one point per station: its mean over the test years
      s <- p %>%
        group_by(stn, DBOreg) %>%
        summarise(obs = mean(y), pred = mean(p), .groups = "drop") %>%
        mutate(region = factor(paste("DBO", DBOreg), names(COLR)))

      lim <- range(c(s$obs, s$pred))
      lim <- lim + c(-1, 1) * 0.05 * diff(lim)
      s %>%
        mutate(panel = sprintf("%s (prediction skill %+.2f)", P$title, sk)) %>%
        ggplot(aes(pred, obs, colour = region)) +
        geom_abline(
          slope = 1,
          intercept = 0,
          linetype = "22",
          colour = "grey45",
          linewidth = 0.4
        ) +
        geom_point(size = 2.6) +
        facet_wrap(~panel) +
        scale_colour_manual(values = COLR, name = NULL, drop = FALSE) +
        coord_equal(xlim = lim, ylim = lim) +
        labs(x = paste("Predicted", P$what), y = paste("Observed", P$what)) +
        theme_bw(base_size = 10) +
        theme(
          panel.grid.minor = element_blank(),
          strip.background = element_rect(fill = "grey95", colour = "grey80"),
          plot.title = element_text(size = 10.5),
          plot.title.position = "plot"
        )
    }
    top <- wrap_plots(
      panel(PANELS[[1]]) + labs(title = "Spatial distribution predictions"),
      panel(PANELS[[2]]),
      nrow = 1
    ) +
      plot_layout(guides = "collect") &
      theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0))

    # ---- bottom row: bias ------------------------------------------------------
    PT <- 3.6
    RUNG_LAB <- rung_labels(read_table("skill"))
    COLS <- setNames(as.character(PAL[names(RUNG_LAB)]), RUNG_LAB)

    pool <- read_table("bias") %>%
      mutate(
        rung_f = factor(RUNG_LAB[rung], RUNG_LAB),
        x = factor(MLAB[model], MLAB)
      )
    stopifnot(!anyNA(pool$rung_f))

    # the axis follows the data out to the next 5%, always including zero
    LO <- min(0, floor(min(pool$pct) / 5) * 5)
    HI <- max(0, ceiling(max(pool$pct) / 5) * 5)

    dodge <- position_dodge(width = 0.68, preserve = "single")
    bias_plot <- ggplot(pool, aes(x, pct, colour = rung_f, group = rung_f, shape = x)) +
      geom_hline(yintercept = 0, colour = "black", linewidth = 0.45) +
      geom_linerange(
        aes(ymin = 0, ymax = pct),
        position = dodge,
        linewidth = 1.1,
        show.legend = FALSE
      ) +
      geom_point(
        size = PT,
        position = dodge,
        show.legend = c(colour = TRUE, shape = FALSE)
      ) +
      scale_colour_manual(values = COLS, name = NULL) +
      scale_shape_manual(
        values = setNames(as.integer(MSHAPE), MLAB),
        guide = "none"
      ) +
      scale_y_continuous(breaks = seq(-100, 100, 5), labels = function(z) {
        ifelse(z == 0, "0%", sprintf("%+.0f%%", z))
      }) +
      coord_cartesian(ylim = c(LO, HI)) +
      # the series legend sits inside the panel, bottom left, below the RF static bars
      guides(
        colour = guide_legend(
          override.aes = list(size = 3.4, shape = 16),
          position = "inside",
          ncol = 1
        )
      ) +
      labs(x = NULL, y = "Bias", title = "Bias of each model") +
      theme_bw(base_size = 10) +
      theme(
        panel.grid.minor = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.border = element_rect(colour = "grey55", linewidth = 0.4),
        axis.text.x = element_text(size = 8.5, colour = "grey15"),
        axis.text.y = element_text(size = 8),
        legend.position.inside = c(0.015, 0.03),
        legend.justification.inside = c(0, 0),
        legend.background = element_rect(
          fill = alpha("white", 0.9),
          colour = NA
        ),
        legend.key.size = unit(3.8, "mm"),
        legend.margin = margin(0, 0, 0, 0),
        legend.text = element_text(size = 8),
        plot.title = element_text(size = 10.5),
        plot.title.position = "plot"
      )

    g <- top / bias_plot + plot_layout(heights = c(1, 0.85))
    ggsave(
      "figures/fig4.png",
      g,
      width = 180,
      height = 200,
      units = "mm",
      dpi = 300
    )
    ggsave("figures/fig4.pdf", g, width = 180, height = 200, units = "mm")
  }))
}

# ==============================================================================================
# fig5  Trajectory predictions: total biomass (Global, DBO 1, DBO 2)
# ==============================================================================================
#
# Three trajectories of total biomass, one row each:
#   Global   the global trajectory: the year effect after station means
#   DBO 1    the regional trajectory: that region's departure from the year effect
#   DBO 2    as DBO 1
# EACH ROW SHOWS THE MODEL THAT WINS THAT CELL IN fig3 (best in the skill table), and each
# panel's label names its model.
# Currently gam_dynamic for Global and rf_static for DBO 1 and DBO 2.
#
# OBSERVED values are drawn for every year (2000-2012 and 2013-2019); PREDICTIONS for the test
# years only. The series and their skill are read from data/total_biomass_trajectories.rds (04;
# trajectory_series() in functions.R).
#
# Left column: the component trajectory. Right column: the same panel as plain means (the network
# mean for Global, the region mean for DBO 1 and DBO 2), nothing removed, so they retain the level
# and the 2013 step that the trajectory view takes out.
#
# The decomposition is applied WITHIN EACH BLOCK, as the canonical analysis does, so the
# trajectory column shows the same parts that fig3 scores. Each block is therefore centred on its
# own means, and the step at the boundary (the dashed rule) is not readable from the trajectory
# column.
#
# Panel titles carry prediction skill, 1 - SSE/SS_obs on the plotted series over the test years
# (traj_skill() in functions.R). It is close to fig3's but not equal: here each year's mean
# counts once, while fig3 scores the same parts on every station-year.
# The lines break at 2002, 2008 and 2010, which were dropped for missing environmental data, and
# at 2009, when there was no SWL cruise.
#
# Output: figures/fig5.{png,pdf}

if (want(5)) {
  invisible(local({
    # one row per panel: response, trajectory panel, the fig3 cell it shows, its saved tables
    ROWS <- tibble(
      key = c("Global total", "DBO 1 total", "DBO 2 total"),
      resp = "Total biomass",
      rung = "total",
      panel = c("Global", "DBO 1", "DBO 2"),
      part = c("tr_global", "tr_1", "tr_2"),
      name = "total_biomass"
    )
    # each row shows the model that wins its cell in fig3
    ROWS <- ROWS %>%
      left_join(
        read_table("skill") %>% filter(best) %>% select(rung, part, model),
        by = c("rung", "part")
      )
    stopifnot(!anyNA(ROWS$model))
    ser <- pmap_dfr(ROWS, function(key, resp, panel, name, model, ...) {
      readRDS(sprintf("data/%s_trajectories.rds", name)) %>%
        filter(panel == !!panel, model == !!model) %>%
        mutate(key = key, resp = resp)
    })

    # ---- figure: one row per panel, trajectory left, mean series right ----------------------------
    # Goldfinch palette: observed the dark step of the gold ramp, predicted gold
    OBS5 <- "#68481F"
    PRD5 <- "#E09A42"
    YRS <- range(ser$year)
    BOUND <- (max(ser$year[ser$set == "train"]) +
      min(ser$year[ser$set == "test"])) /
      2

    panel5 <- function(k, v) {
      s <- filter(ser, key == k, view == v)
      ylab <- if (v == "trajectory") {
        sprintf("Component trajectory\n(%s)", tolower(s$resp[1]))
      } else {
        sprintf("Mean %s", tolower(s$resp[1]))
      }
      # the response is named on the y axis; the strip carries panel, model and skill
      ttl <- sprintf(
        "%s, %s (prediction skill %+.2f)",
        s$panel[1],
        MLAB[[s$model[1]]],
        s$skill[1]
      )
      s %>%
        select(year, Observed, Predicted) %>%
        complete(year = YRS[1]:YRS[2]) %>%
        pivot_longer(
          c(Observed, Predicted),
          names_to = "series",
          values_to = "val"
        ) %>%
        mutate(strip = ttl) %>%
        ggplot(aes(year, val, colour = series)) +
        geom_vline(
          xintercept = BOUND,
          linetype = "22",
          colour = "grey45",
          linewidth = 0.7
        ) +
        geom_line(linewidth = 0.8, na.rm = TRUE) +
        geom_point(size = 1.7, na.rm = TRUE) +
        facet_wrap(~strip) +
        scale_colour_manual(
          values = c(Observed = OBS5, Predicted = PRD5),
          name = NULL
        ) +
        scale_x_continuous(breaks = seq(2002, 2018, 4), limits = YRS) +
        scale_y_continuous(expand = expansion(mult = c(0.08, 0.08))) +
        labs(x = NULL, y = ylab) +
        theme_bw(base_size = 10) +
        theme(
          panel.grid.minor = element_blank(),
          strip.background = element_rect(fill = "grey95", colour = "grey80"),
          strip.text = element_text(size = 8.5)
        )
    }

    g5 <- wrap_plots(
      unlist(
        lapply(ROWS$key, function(k) {
          list(panel5(k, "trajectory"), panel5(k, "mean"))
        }),
        recursive = FALSE
      ),
      ncol = 2
    ) +
      plot_layout(guides = "collect", axes = "collect_x") +
      plot_annotation(
        title = "Trajectory predictions",
        theme = theme(plot.title = element_text(size = 11))
      ) &
      theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0))
    ggsave(
      "figures/fig5.png",
      g5,
      width = 180,
      height = 165,
      units = "mm",
      dpi = 300
    )
    ggsave("figures/fig5.pdf", g5, width = 180, height = 165, units = "mm")
  }))
}

# ==============================================================================================
# fig6  SHAP attribution of prediction skill and bias: RF dynamic and RF static
# ==============================================================================================
#
# How each variable moves a forest's test-set skill in fig3's spatial distribution and global and
# regional trajectories, and its bias, for total biomass and both random forests in one figure.
# Panels, row by row: spatial distribution, Global, DBO 1, DBO 2, DBO 3, bias.
#
# THE TWO FORESTS SHARE EACH ROW: RF static as the wide dark bar, RF dynamic as the narrow gold bar
# drawn inside it, so both stay visible whether they agree in sign or not. Each panel's label
# gives both forests' skill (or bias).
#
# Reads data/total_biomass_shap_attribution_{rf_dynamic,rf_static}.rds from script 04: TreeSHAP
# of the saved forest, with each part's skill and the bias split exactly across the variables
# (shap_attribution() in functions.R, which states the formulas). Latitude and longitude are
# summed into one variable. In a skill panel a positive bar moves the predicted component toward
# the observed one, a negative bar away, and each forest's bars sum to its skill in the panel.
#
# The bias panel is in percent of the observed mean, as the bias row of fig4. Its first row is
# the baseline gap, the bias the forest would have with every variable at its training average,
# and the others each variable's push on the mean prediction; each forest's bars add up to its
# bias.
#
# Output: figures/fig6.{png,pdf}

if (want(6)) {
  invisible(local({
    PARTS <- c(
      ab = "Spatial distribution",
      tr_global = "Global",
      tr_1 = "DBO 1",
      tr_2 = "DBO 2",
      tr_3 = "DBO 3",
      bias = "Bias"
    )
    NICE <- c(
      Depth = "Depth",
      Position = "Latitude/longitude",
      Temp = "Bottom temperature",
      Salinity = "Bottom salinity",
      integchla = "Integrated chl a",
      sedchla = "Sediment chl a",
      Ammonia = "Ammonia",
      NiTriTra = "Nitrite + nitrate",
      Silicate = "Silicate",
      phigte5 = "Silt and clay (>=5 phi)",
      TOC = "Sediment TOC",
      cn = "Sediment C:N"
    )
    MODS <- c("rf_dynamic", "rf_static")
    COLM <- setNames(c("#E09A42", "#68481F"), MLAB[MODS]) # gold and the dark end of the ramp

    res <- map_dfr(MODS, function(m) {
      readRDS(sprintf("data/total_biomass_shap_attribution_%s.rds", m)) %>%
        filter(part %in% names(PARTS)) %>%
        mutate(model = MLAB[[m]])
    })
    stopifnot(all(res$var %in% c("Baseline", names(NICE))))

    # one panel per part. The bias panel has one more row, the baseline gap; its bars add up to
    # the bias as the skill panels' bars add up to their skill.
    one <- function(k, xlab = NULL, show_y = TRUE) {
      d <- filter(res, part == k)
      lev <- rev(NICE[names(NICE) %in% d$var])
      if (k == "bias") lev <- c(lev, Baseline = "Baseline")
      tot <- setNames(distinct(d, model, total)$total, distinct(d, model, total)$model)
      strip <- if (k == "bias") {
        sprintf(
          "Bias\nRF dynamic %+.1f%%\nRF static %+.1f%%",
          tot[["RF dynamic"]],
          tot[["RF static"]]
        )
      } else {
        sprintf(
          "%s\nRF dynamic %+.2f   RF static %+.2f",
          PARTS[[k]],
          tot[["RF dynamic"]],
          tot[["RF static"]]
        )
      }
      d <- d %>%
        mutate(
          lab = factor(ifelse(var == "Baseline", "Baseline", NICE[var]), lev),
          strip = strip
        )
      ggplot(d, aes(contrib, lab, fill = model)) +
        geom_vline(xintercept = 0, linewidth = 0.45) +
        # RF static wide underneath, RF dynamic narrow on top
        geom_col(data = filter(d, model == "RF static"), width = 0.8) +
        geom_col(data = filter(d, model == "RF dynamic"), width = 0.38) +
        facet_wrap(~strip) +
        scale_fill_manual(values = COLM, breaks = names(COLM), name = NULL) +
        labs(x = xlab, y = NULL) +
        theme_bw(base_size = 9.5) +
        theme(
          panel.grid.minor = element_blank(),
          panel.grid.major.y = element_line(linewidth = 0.25),
          strip.background = element_rect(fill = "grey95", colour = "grey80"),
          strip.text = element_text(size = 8.5),
          axis.text.y = if (show_y) element_text() else element_blank(),
          axis.ticks.y = if (show_y) element_line() else element_blank()
        )
    }

    # the variable names on the left column only, and on the bias panel, which has its own.
    # free() keeps the bias panel's names inside its cell, so they do not push the right column
    # over.
    g <- wrap_plots(
      one("ab"),
      one("tr_global", show_y = FALSE),
      one("tr_1"),
      one("tr_2", show_y = FALSE),
      one("tr_3", xlab = "Contribution to prediction skill"),
      free(one("bias", xlab = "Contribution to bias\n(% of the observed mean)")),
      ncol = 2,
      heights = c(1, 1, 13 / 12)
    ) +
      plot_layout(guides = "collect") +
      plot_annotation(
        title = "SHAP attribution of prediction skill and bias: total biomass",
        theme = theme(plot.title = element_text(size = 10.5))
      ) &
      theme(legend.position = "bottom")
    ggsave(
      "figures/fig6.png",
      g,
      width = 180,
      height = 205,
      units = "mm",
      dpi = 300
    )
    ggsave("figures/fig6.pdf", g, width = 180, height = 205, units = "mm")
  }))
}
