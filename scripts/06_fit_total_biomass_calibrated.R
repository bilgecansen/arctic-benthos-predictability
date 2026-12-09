# 06  Total biomass after calibration
#
# A separate line of analysis, drawn in fig4b and, next to 04's predictions, in fig6. Fourth-root
# total biomass through the same five models as 04 (rf_static, rf_dynamic, rf_svc, gam_static,
# gam_dynamic), trained on 2000-2012 and predicted for 2013-2019, with four more environmental
# variables removed from every model (CAL_DROP): integrated chl a, silt and clay, bottom
# temperature and silicate. Everything else is as in 04: the same rows, inclusion criteria, model
# settings and skill.
#
# Input   data/dbo_class.csv                              the "Total" rows
#         data/decomp_dbo_traintest.rds                   from 01, via setup_env()
#         data/dbo_env.csv                                ice breakup, via setup_env()
# Output  data/total_biomass_calibrated_preds.rds         test-block predictions: station-year x
#                                                         model
#         data/total_biomass_calibrated_skill.rds         skill per model and part, with the best
#                                                         model
#         data/total_biomass_calibrated_bias.rds          bias per model
#         data/total_biomass_calibrated_trajectories.rds  observed and predicted trajectories
#                                                         per model (fig6)
#
# Models, inclusion criteria and skill are defined in scripts/functions.R.

source("scripts/functions.R")

# CAL_DROP (functions.R) is removed from every model, in addition to phosphate
E <- setup_env(drop = c(DROP, CAL_DROP))
stopifnot(!any(CAL_DROP %in% E$TM$vars))

d <- rd("dbo_class.csv") %>%
  filter(class == "Total") %>%
  rename(taxon = class)

res <- fit_response(d, rung = "total", col = "biomass", resp = fourth, E = E)

save_response(res, "total_biomass_calibrated")

save_result(
  trajectory_series(
    d,
    col = "biomass",
    resp = fourth,
    E = E,
    preds = res$preds
  ),
  "total_biomass_calibrated",
  "trajectories"
)
