# Warming, nutrients, and invertebrate production in Icelandic streams
# Original scripts written by W.F. Cross; revised/streamlined/organized here by Claude (Anthropic)

Data and R code for:

> Cross, W. F., Benstead, J. P., Huryn, A. D., Hood, J. M., Ólafsson, J. S., & Gíslason, G. M. Combined effects of temperature and nutrient enrichment on invertebrate production and trophic transfer efficiencies in streams. *In preparation.*

We measured invertebrate biomass, secondary production, and gross primary production (GPP) in four geothermal streams (9.7–15.1 °C) in the Hengill area of Iceland during three summers: ambient nutrients (2015), added phosphorus (2016), and added nitrogen (2017).

## How to reproduce the results

1. Install R (4.3 or later) and the packages: `install.packages(c("tidyverse", "brms", "patchwork"))`. `brms` also needs a C++ compiler ([instructions](https://mc-stan.org/install/)).
2. Open `Iceland_production.Rproj` in RStudio.
3. Run the scripts in order.

| Script | What it does | Time |
|---|---|---|
| `scripts/1_models.R` | Fits all six models. Makes Tables 1 and 2 and the other numbers in the text. | about 5 minutes |
| `scripts/2_figures.R` | Makes Figures 1–4, S1, and S3. | under 1 minute |
| `scripts/0_production_from_counts.R` | Optional. Recalculates biomass and production from the raw counts. | under 1 minute |

Model results are already saved in `output/`, so the figures can be made without fitting the models.

The models use random sampling, so results can differ from the paper in the last decimal place or two. This is expected.

## Data

Streams are identified by number: 11 (9.7 °C), 18 (10.3 °C), 9 (12.7 °C), and 6 (15.1 °C). These temperatures are July–August means.

**`invertebrates_by_taxon.csv`**: biomass and production of each taxon. Used in the models.

| Column | Meaning |
|---|---|
| `stream`, `year`, `taxon` | Taxon codes are listed in `length_mass.csv`. `GAST` is the snail *Ampullaceana balthica* (`AMPU` in Figure 1). |
| `biomass_1` to `biomass_6` | Biomass on each sampling date (mg dry mass m⁻²), mean of 1000 bootstraps |
| `production_1` to `production_5` | Daily production in each interval between dates (mg dry mass m⁻² d⁻¹), mean of 1000 bootstraps |

**`snail_bootstraps.csv`**: the 1000 bootstrap estimates for *A. balthica*, with the same columns. Used in Figure S3.

**`metabolism_daily.csv`**: daily stream metabolism.

| Column | Meaning |
|---|---|
| `GPP_gC`, `ER_gC`, `NEP_gC` | Gross primary production, ecosystem respiration, and net ecosystem production (g C m⁻² d⁻¹), posterior medians. `_l95` and `_u95` are 95% credible limits. |
| `GPP_gO2`, `ER_gO2` | The same in g O₂ m⁻² d⁻¹ |
| `temp_C`, `discharge_m3_s`, `depth_m`, `width_m` | Daily mean temperature, discharge, depth, and width |
| `light` | Daily light |

**`sample_dates.csv`**: the six invertebrate sampling dates in each summer, days since the previous date, and stream temperature on that date.

**`invertebrate_counts.csv`**: number of animals in each Surber sample (0.0225 m²). The columns `0.5` to `70` are body lengths in mm. `CHIROp` (chironomid pupae) was counted but not used for biomass or production.

**`length_mass.csv`**: taxon names, length–mass equations (dry mass in mg = a × length^b), and the growth rule for each taxon. A growth rule is either a growth regression, defined in `0_production_from_counts.R`, or a constant daily rate.

**`growth_rates.csv`**: measured growth rates used in the growth regressions. `IGR` is the instantaneous growth rate (d⁻¹), `mean_mass` is body mass (mg), and `tempC` is temperature.

