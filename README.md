# Maternal RSV vaccination and respiratory hospitalizations among infants in Brazil, 2022–2026

R code for the nationwide interrupted time-series analysis comparing hospital admissions and severe outcomes among infants younger than 6 months in January–September 2026, after the introduction of maternal RSV vaccination in the Brazilian Unified Health System, with those expected from the trend and seasonality of the reference period. The primary analysis of the manuscript uses January 2023–December 2025 as the reference period (`R/24_its_manuscrito_sem_2022.R`); scripts 00–06 reproduce the earlier analysis with 2022–2025 as reference.

## Data

All sources are public. Monthly counts are aggregated for Brazil; no record linkage was performed.

| Source | Content | Script |
|:---|:---|:---|
| SIVEP-Gripe (OpenDataSUS) | Hospitalized SARI, RSV confirmation, ICU admission, invasive mechanical ventilation, death, breastfeeding | `01_sivep_gripe.R` |
| SIH-RD (DATASUS, via [microdatasus](https://github.com/rfsaldanha/microdatasus)) | Admissions for pneumonia (ICD-10 J12–J18) and acute bronchiolitis (J21) | `02_sih.R` |
| SINASC and SIM (DATASUS) | Live births and infant deaths by state and month (`data/`) | `03_monthly_series.R` |
| ANS (TabNet) | Health plan coverage of infants <1 year by state, December 2021–2025 and September 2026 (`data/ans_coverage_lt1_uf.csv`); used to obtain infants without private health plan, the denominator of SIH-SUS outcomes | `03_monthly_series.R` |

`data/brazil_monthly_series.csv` contains the monthly series used in the models (infants <3 months, <6 months, and 3 to <6 months), so scripts 04 and 06 can be run without downloading the microdata.

## Scripts

| Script | Description |
|:---|:---|
| `R/00_setup.R` | Packages, study period, and helper functions |
| `R/01_sivep_gripe.R` | Hospitalized SARI cases among infants <6 months |
| `R/02_sih.R` | Pneumonia and bronchiolitis admissions among infants <6 months |
| `R/03_monthly_series.R` | Infant population, monthly series, correction of deaths for missing outcome, and correction of SIH admissions and SIVEP-Gripe cases for reporting delay (nowcasting) |
| `R/04_its_models.R` | Negative binomial interrupted time-series models (spline trend as primary analysis; sensitivity analyses with other trend specifications and delay-corrected SIH counts), expected events, and differences |
| `R/05_breastfeeding.R` | Breastfeeding among hospitalized infants (descriptive) |
| `R/06_figures.R` | Figures |
| `R/run_all.R` | Runs all scripts in sequence |

## Additional analyses

| Script | Description |
|:---|:---|
| `R/07_serie_controle_6a11m.R` | Monthly series of infants 6–11 months (control group) |
| `R/08_its_controlada_6a11m.R` | Controlled interrupted time series (6–11 months as control) |
| `R/09_series_uf_lt6_6a11m.R` | Monthly series by state for infants <6 and 6–11 months (`data/controle_6a11m/`) |
| `R/10_modelos_brasil_regiao_uf.R` | Uncontrolled and controlled models for Brazil, regions, and states |
| `R/11_metanalise_uf.R` | Random-effects meta-analysis of state estimates |
| `R/12_mapa_uf.R` | Map of state estimates |
| `R/13_modelos_sem_2022.R` | Models for Brazil, regions, and states with reference period 2023–2025 |
| `R/14_cobertura_vacinal_uf.R` | Maternal RSV vaccine coverage by state (SI-PNI doses ÷ SINASC births; `data/cobertura/`) |
| `R/15_mapa_cobertura_uf.R` | Maps of cumulative and monthly coverage |
| `R/16_dose_resposta_cobertura.R` | Dose–response: meta-regression and continuous difference-in-differences |
| `R/17_cobertura_did_quase_experimento.R` | Difference-in-differences by coverage group |
| `R/18_rodar_tudo_V2112ANALISIS.R` | Runs scripts 13–17 |
| `R/19_did_regiao_mes.R` | Difference-in-differences with region × month fixed effects |
| `R/20_dose_resposta_quartis.R` | Dose–response by coverage quartile |
| `R/21_tercis_corte80.R` | Coverage tertiles and ≥80% vs <80% cut-off |
| `R/22_tercis_completo.R` | Full tertile analysis: difference-in-differences, 6–11-month control, triple difference, event study, continuous exposure |
| `R/23_testes_poisson.R` | Poisson assumptions and robustness: Pearson dispersion, RESET, negative binomial, leave-one-state-out, state bootstrap |
| `R/24_its_manuscrito_sem_2022.R` | Interrupted time series of the manuscript with reference period January 2023–December 2025 and post-introduction period January–September 2026: spline trend with a knot at January 2025 (primary) and sensitivity specifications |

The coverage analyses (scripts 14–23) are ecological and complementary to the interrupted time series. Scripts 19–23 use `fixest`; script 11 uses `metafor`; maps use `sf`.

Reporting-delay correction (sensitivity analysis): for SIH-RD, the delay is the number of months between admission and the processing month; for SIVEP-Gripe, it is the number of days between the first day of the month of symptom onset and the date the case entered the system (`DT_DIGITA`) or, for RSV outcomes, the later of this date and the date of the positive RSV result (`DT_PCR` or `DT_RES_AN`). Delay distributions are estimated from the reference years (`delay_years` in `00_setup.R`, 2022–2025) by state (national distribution when there are fewer than 200 events), and corrected counts for 2026 are the sum of the inverse of the probability of being available at the time of extraction.

Set the working directory at the top of each script (`setwd`) to the folder of the repository and run the scripts in order. Results are written to `output/`.

R packages: `data.table`, `lubridate`, `MASS`, `sandwich`, `ggplot2`, `ggrepel`, `fixest`, `metafor`, `sf`, and `microdatasus` (>= 3.0.0, only for `02_sih.R`). Analyses were performed in R 4.3.3.
