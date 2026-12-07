# 09  Skill and bias of every model
#
# One table with a row for each response and model and a column for each component: the spatial
# distribution, the global trajectory, the DBO 1, DBO 2 and DBO 3 regional trajectories, the
# station trajectory and the bias. fig3a draws the best model of each component only, and not the
# bias. The refined-predictor models of 06 are not in the table; fig3b draws all of them.
#
# Skill is 1 - SSE / SS on the test years, as in fig3. The bias is the mean prediction minus the
# mean observation, in percent of the observed mean, so a negative value means the model predicts
# less than was observed. Together the seven columns cover the whole of the squared error (see
# bias_of() in functions.R).
#
# NOTHING IS CALCULATED HERE: the values are read from the saved tables, arranged and rounded, to
# two decimals for skill and one for bias.
#
# Input   data/{family_biomass,class_biomass,total_biomass,alpha_richness}_{skill,bias}.rds
#                                                  from 02-05
# Output  tables/skill_and_bias.csv

suppressMessages(library(tidyverse))

# tables/ is not in the repository, so a fresh copy has to make it
dir.create("tables", showWarnings = FALSE)

# the responses, in row order
RESPONSES <- c(
  family_biomass = "Family biomass",
  class_biomass = "Class biomass",
  total_biomass = "Total biomass",
  alpha_richness = "Family richness"
)
MODELS <- c(
  rf_static = "RF static",
  rf_dynamic = "RF dynamic",
  rf_svc = "RF decomposed",
  gam_static = "GAM static",
  gam_dynamic = "GAM dynamic"
)
# the components, in column order
COMPONENTS <- c(
  ab = "Spatial distribution",
  tr_global = "Global trajectory",
  tr_1 = "DBO 1 trajectory",
  tr_2 = "DBO 2 trajectory",
  tr_3 = "DBO 3 trajectory",
  st = "Station trajectory",
  bias = "Bias (%)"
)

cells <- map_dfr(names(RESPONSES), function(r) {
  skill <- readRDS(sprintf("data/%s_skill.rds", r)) %>%
    transmute(model, part, value = sprintf("%.2f", skill))
  bias <- readRDS(sprintf("data/%s_bias.rds", r)) %>%
    transmute(model, part = "bias", value = sprintf("%.1f", pct))
  bind_rows(skill, bias) %>%
    mutate(response = r)
})

out <- cells %>%
  mutate(
    Response = factor(RESPONSES[response], RESPONSES),
    Model = factor(MODELS[model], MODELS),
    part = factor(COMPONENTS[part], COMPONENTS),
    value = sub("^-(0\\.0+)$", "\\1", value) # no minus sign on a value that rounds to zero
  ) %>%
  select(Response, Model, part, value) %>%
  arrange(Response, Model, part) %>%
  pivot_wider(names_from = part, values_from = value)
stopifnot(
  nrow(out) == length(RESPONSES) * length(MODELS),
  identical(names(out), c("Response", "Model", unname(COMPONENTS))),
  !anyNA(out)
)

write_csv(out, "tables/skill_and_bias.csv")
