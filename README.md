# Mobility limitation, PREVENT risk and cause of death (NHANES 2003 to 2018)

Analysis code and data for a cohort of 6,940 adults aged 60 to 79 years without reported cardiovascular disease, examined in the National Health and Nutrition Examination Survey (NHANES) from 2003 to 2018 and linked to death records through December 31, 2019.

## Run the analysis

Set the working directory to this folder and run the scripts in this order.

| Script | What it does | What it writes |
|---|---|---|
| `code/01_build_data.R` | reads the raw files, derives the variables and calculates PREVENT risk | `data/cohort.rds` |
| `code/02_models.R` | cause-specific Cox models, further adjustment, interactions and sensitivity analyses | `results/setup.rds`, `results/models.csv` |
| `code/02b_time_period_selection.R` | proportional hazards, follow-up limited to 5 and 10 years, survey cycles, selection weights, participants outside the body mass index range, overlap of the groups and a wider definition of cardiovascular death | `results/further_checks.csv`, `results/proportional_hazards.csv`, `results/overlap.csv` |
| `code/03_absolute_risk.R` | 10-year risks, the noncardiovascular share of the excess deaths, survival at 2.5 years, the C statistic and the exploratory hazard matching, with jackknife intervals | `results/absolute_risk.csv`, `results/cells.csv`, `results/curves.csv` |
| `code/03c_mortality_mix_and_horizon.R` | causes of death with and without limitation at 5 and 10 years, with a separate baseline hazard in each group and with follow-up limited to 10 years | `results/mortality_mix.csv` |
| `code/03d_causes_of_death.R` | hazard ratios and 10-year risk differences by underlying cause of death | `results/causes.csv` |
| `code/04_descriptive.R` | participant characteristics, prevalence, grip strength and multiple imputation | `results/table1.csv`, `results/prevalence.csv`, `results/imputation.csv` |
| `code/04b_missing_by_cycle.R` | missing values in each survey cycle | `results/missing_by_cycle.csv` |
| `code/04c_depressive_symptoms.R` | missing PHQ-9 scores and multiple imputation within the 2005 to 2018 cycles | `results/phq_missing.csv`, `results/imputation_2005_2018.csv` |
| `code/05_figures.R` | Figures 1 to 4 | `figures` |
| `code/05b_supplementary_figures.R` | Supplementary Figures S1 and S2 | `figures`, `results/overlap_cells.csv` |
| `code/06_tables.R` | Tables 1 and 2 and Supplementary Tables S1 to S3 | `results/tables` |
| `code/07_analytic_data.R` | analytic dataset and data dictionary | `data/analytic_data.csv`, `data/data_dictionary.csv` |

The scripts also save intermediate `.rds` files in `results`; these are not stored here because every run writes them again. `code/05_figure_setup.R` holds the colors and helper functions that both figure scripts load. The multiple imputation takes about 5 minutes in `04_descriptive.R` and 4 minutes in `04c_depressive_symptoms.R`; the other scripts take about 5 minutes together.

## Data

- `data/raw`: the public NHANES files for 2003 to 2018 (demographics, body measures, blood pressure, questionnaires, prescription medications, laboratory files and grip strength) and the 2019 public-use linked mortality files, as released by the National Center for Health Statistics.
- `data/prevent_base_coefficients.csv`: published coefficients of the base PREVENT equations (Khan et al., Circulation 2024).
- `data/cohort.rds`: all participants of the eight cycles, of every age, with the derived variables. The survey design is built on this file and then restricted to the cohort.
- `data/analytic_data.csv`: the 6,940 analyzed participants, one row each. `data/data_dictionary.csv` explains every column.

The raw files can also be downloaded from https://wwwn.cdc.gov/nchs/nhanes/ and https://www.cdc.gov/nchs/data-linkage/mortality-public.htm.

## Software

R 4.3.3 with data.table 1.14.10, haven 2.5.4, survey 4.2.1, survival 3.5.8, mice 3.16.0, ggplot2 3.4.4, patchwork 1.2.0, ragg 1.2.7 and scales 1.3.0.
