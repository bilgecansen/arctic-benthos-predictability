# arctic-benthos-predictability

R scripts and data for the manuscript titled "Decomposing predictions reveals the limits to predictability in Arctic benthic communities".

The analysis uses benthic infauna from the Distributed Biological Observatory (DBO) in the northern Bering and Chukchi seas: 16 stations in three regions (DBO 1–3), sampled in 16 years (2000, 2001, 2003–2007 and 2011–2019), 242 station-years in all. Five species distribution models are trained on 2000–2012 and predict 2013–2019 for four responses: family, class and total biomass and family richness (alpha). Their prediction error is split into the spatial distribution and the global, regional and station trajectories.

## Data

Everything the analysis reads is in four CSV files in `data/`. They join on `StationNme` and `DataYear`.

| file | rows | contents |
|---|---|---|
| `dbo_env.csv` | 242 | one row per station-year: grab ID, station, year, region, position, depth, eleven environmental variables, sea ice breakup |
| `dbo_family.csv` | 37,752 | family biomass, long format: all 156 families in the SWL family files at every station-year |
| `dbo_class.csv` | 2,420 | class biomass, long format: 9 classes at every station-year, plus total biomass as class `Total` |
| `dbo_richness.csv` | 242 | family richness per station-year |

**`dbo_env.csv` columns.** Units follow the NOAA source workbooks.

| column | description |
|---|---|
| `uniqueID` | NOAA grab identifier |
| `StationNme`, `DataYear`, `DBOreg` | station, year and DBO region (1, 2, 3) |
| `Latitude`, `Longitude` | grab position |
| `Depth` | water depth (m) |
| `Temp`, `Salinity` | water temperature (°C) and salinity |
| `integchla`, `sedchla` | integrated water-column and sediment chlorophyll *a* |
| `Ammonia`, `Phosphate`, `NiTriTra`, `Silicate` | ammonium, phosphate, nitrite + nitrate and silicate |
| `phigte5` | percentage of sediment finer than 5 phi (mud) |
| `TOC`, `cn` | sediment total organic carbon and carbon:nitrogen ratio |
| `breakup` | ice breakup: the day of year on which the winter's sea ice cover ended |

**Biomass** in `dbo_family.csv` and `dbo_class.csv` is in grams carbon, as in the NOAA workbooks, untransformed. Zeros are kept as observed absences. The analysis models the fourth root.

### How the data were prepared

The CSVs were built from the NOAA DBO benthic infauna family-level files and class workbook, the NOAA environmental workbooks and the NSIDC Sea Ice Index daily sea ice concentration (G02135, 25 km grid), 1 September 1999 to 31 December 2019. The preparation code is not part of this repository.

- **Station-years.** The scripts use grabs from SWL cruises at DBO 1–3 stations. Stations DBO2.7, BCL6C and UTBS2A are excluded, as are the late-starting stations SEC2–SEC8 and the years 2008 and 2010, when the nutrients are missing at most stations and only 5 and 6 of the 16 stations have every environmental variable. Grabs missing any environmental variable are dropped, which removes 2002, when the nutrients are missing at every station. There was no SWL cruise in 2009.
- **Families and classes.** No taxon is filtered when the CSVs are built: they hold every family and class at every station-year. Which taxa are modelled is decided by the scripts (see Inclusion, under Models). Of the ten NOAA class columns, the residual `Others` bin is excluded, leaving nine classes.
- **Family biomass** comes from the NOAA family-level files of the SWL cruises. Rows marked (X), which NOAA leaves out of its biomass totals, and fragment rows are dropped. A family renamed during 2000–2019 is merged under its latest name, so that each family has one series: for example Pholoidae into Sigalionidae, Montacutidae and Kelliidae into Lasaeidae, Scalibregmidae into Scalibregmatidae, and Haustoriidae into Pontoporeiidae. Four misspelled names are merged into the correct spelling (Ischyroceridae, Dorvilleidae, Sabellariidae and Enchytraeidae).
- **Total biomass** is the NOAA `TotGC` column, the sum of all ten class columns.
- **Family richness** is the number of families with biomass above zero in the grab, counted over all 156 families in `dbo_family.csv`.
- **Ice breakup.** Daily concentration is extracted at each station. For a cruise in year *t*, the ice year runs from 1 September of *t* − 1 to 31 August of *t*. Ice breakup is the day of year after the last day of the longest continuous run of days at 15% concentration or more. Two station-years with no ice at all (SLIP1 and SLIP2 in 2018) take the station's earliest ice breakup in 2000–2019 (day 34, in 2019, the earliest in the network).

## Pipeline

Run the scripts in order from the project root. The randomization test of figure 4a (07) takes about 18 minutes on 12 cores and that of figure 4b (07b) about a minute; everything else takes under a minute in all. The repository holds only the scripts and the four input tables: every `.rds` file in `data/` and everything in `figures/` and `tables/` is made by the scripts.

```bash
for f in scripts/0*_*.R; do Rscript "$f"; done
```

| script | does | writes |
|---|---|---|
| `01_wrangle_dbo_decomp_traintest.R` | splits the years into training (2000–2012, 131 station-years) and test (2013–2019, 111) and decomposes each environmental variable within each block into spatial, global, regional and residual parts | `data/decomp_dbo_traintest.rds` |
| `02_fit_family_biomass.R` | family biomass through the five models; skill in every part of the decomposition with the best model marked, and bias | `data/family_biomass_{preds,skill,bias}.rds` |
| `03_fit_class_biomass.R` | class biomass, as 02 | `data/class_biomass_{preds,skill,bias}.rds` |
| `04_fit_total_biomass.R` | total biomass, as 02; also the observed and predicted trajectories, and SHAP values of the dynamic random forest on the test years, with its skill split by variable | `data/total_biomass_{preds,skill,bias,trajectories}.rds`, `data/total_biomass_shap_rf_dynamic.rds`, `data/total_biomass_shap_attribution_rf_dynamic.rds` |
| `05_fit_alpha_richness.R` | family richness, as 02 | `data/alpha_richness_{preds,skill,bias}.rds` |
| `06_fit_total_biomass_calibrated.R` | total biomass with refined predictors: the five models of 04 with integrated chl a, silt and clay, bottom temperature and silicate removed from every model; also the observed and predicted trajectories; a separate line of analysis, drawn in figures 4b and 6 | `data/total_biomass_calibrated_{preds,skill,bias,trajectories}.rds` |
| `07_randomization_test.R` | tests the values of figure 4a that are above zero against their winning model (read from the skill tables) refitted on training data with the response shuffled (1000 shuffles, all cores) | `data/randomization_test.rds` |
| `07b_randomization_test_calibrated.R` | the same test for figure 4b: every model and part above zero, refitted with the calibrated predictors on training data with the response shuffled (1000 shuffles, all cores) | `data/randomization_test_calibrated.rds` |
| `08_plot_figures.R` | draws figures 1–6 from the saved tables; computes nothing, except the made-up examples of figures 2 and 3 | `figures/fig1`–`fig6` (`.png`, `.pdf`) |
| `09_make_table.R` | arranges the saved skill and bias of every model in one table; computes nothing | `tables/skill_and_bias.csv` |
| `functions.R` | the models and every calculation behind the figures (skill, best model, bias, trajectories, SHAP attribution, the made-up examples of figures 2 and 3), shared by scripts 02–08; sourced, not run on its own | — |

`08_plot_figures.R` can draw a subset: `Rscript scripts/08_plot_figures.R 2 4` draws figures 2 and 4.

### Models

The five models differ only in how the environment enters:

| model | trained on | predicts with |
|---|---|---|
| RF static | station means of the environment | each year's raw values in the same slots |
| RF dynamic | raw annual values | raw annual values |
| RF decomposed | spatial, global, regional and residual parts, plus ice breakup's three temporal parts | the same parts |
| GAM static | station means of the environment | each year's raw values in the same slots |
| GAM dynamic | raw annual values, plus a smooth of position | raw annual values |

- **Shared terms.** Every model includes depth, and the forests also include latitude and longitude.
- **Phosphate** is excluded from all models.
- **Fitting.** Forests are fitted taxon by taxon. Each GAM is fitted once across taxa, with taxon-level smooths.
- **Inclusion.** This is the only filter on taxa, and the training data are chosen from the training years alone. A taxon is trained at the stations where it had biomass in at least 5 of the 9 training years, and modelled if there are at least 10 such stations. It is scored at those stations where it also had biomass in at least 5 of the 7 test years, if there are at least 5 of them.
- **Skill.** Skill on the test years is split into four parts: spatial distribution, global trajectory, regional trajectory and station trajectory.
- **Randomization test.** Each value in figure 4 that is above zero is compared with the same model trained on data whose response has been shuffled among the training rows within each taxon, across stations and years together, which breaks the link with the environment. Values at or below zero are not tested. The one-sided p value is the share of 1000 shuffles whose skill reaches the observed value.

### Figures

| figure | content |
|---|---|
| 1 | study area: stations and regions |
| 2 | spatiotemporal and site-level predictions, on a made-up example rather than data (nine sites, 20 years each; `concept_example()` in `functions.R`): left, every site-year pooled; right, the same points by site, with each site's own regression line and its mean |
| 3 | analysis workflow, as a diagram in four steps on a made-up example rather than data (nine stations, three per region; `toy_example()` in `functions.R`): the station time series and their split into training and test years; the five models and their predictions for every station in every test year; the split of the predictions into the spatial distribution and the global, regional and station trajectories; and the same split of each variable's SHAP values, which gives its contribution to the prediction skill of each part. Grid shades are stretched so that the small parts stay visible, and the bars of the regional trajectory pool the three regions |
| 4 | prediction skill by part of the decomposition, in two rows. a: every response, best model per cell. b: potential prediction skill of total biomass with refined predictors, all five models, with integrated chl a, silt and clay, bottom temperature and silicate removed (script 06); axis cut at −0.2. In both rows only values significant in the randomization test (07 for a, 07b for b) are drawn at full strength; values not significant, and values at or below zero, which are not tested, are faded |
| 5 | total biomass: SHAP attribution of the prediction skill of the dynamic random forest to each variable, one panel per variable, in the spatial distribution, the global trajectory and the DBO 1, DBO 2 and DBO 3 regional trajectories; a component's points add up to its skill across the panels |
| 6 | total biomass trajectories: global trajectory and the DBO 1 and DBO 2 regional trajectories (left) and the plain means of the same stations (right); observed in every year, predicted in the test years. Each panel has two predictions, with all predictors (best model from figure 4a) and with refined predictors (best model from figure 4b), and gives the skill of both |

### Table

`tables/skill_and_bias.csv` has one row per response and model (the five models for each of the four responses) and one column per component: prediction skill in the spatial distribution, the global trajectory, the DBO 1, DBO 2 and DBO 3 regional trajectories and the station trajectory, and the bias, as a percentage of the observed mean (negative: the model predicts less than was observed).

## Requirements

R with the packages `tidyverse`, `ranger`, `mgcv`, `treeshap`, `sf`, `rnaturalearth`, `rnaturalearthdata`, `patchwork` and `ggrepel`. The results were produced with R 4.5.2 and these versions:

| package | version |
|---|---|
| tidyverse | 2.0.0 |
| ranger | 0.18.0 |
| mgcv | 1.9.4 |
| treeshap | 0.4.0 |
| sf | 1.1.0 |
| rnaturalearth | 1.2.0 |
| rnaturalearthdata | 1.0.0 |
| patchwork | 1.3.2 |
| ggrepel | 0.9.6 |
