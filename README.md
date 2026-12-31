# Mobility limitation, PREVENT risk and cause of death (NHANES 2003 to 2018)

Analysis code and data for a cohort of 6,940 adults aged 60 to 79 years without reported cardiovascular disease. They were examined in the National Health and Nutrition Examination Survey (NHANES) from 2003 to 2018 and linked to death records through December 31, 2019.

## Run the analysis

Open a terminal in this folder and run all scripts in order:

```
Rscript code/run_all.R
```

The scripts can also be run one at a time in the order of their numbers, with this folder as the working directory. The whole analysis takes 10 to 15 minutes, most of it in script 13.

| Script | What it does | What it writes |
|---|---|---|
| `01_build_cohort.R` | reads the raw files, derives the variables and calculates PREVENT risk | `data/cohort.rds` |
| `02_prepare_model_data.R` | prepares outcomes, follow-up time and splines | `data/model_data.rds` |
| `03_main_models.R` | primary model, degree and type of limitation, Models 2 and 3 | `main_models.csv` |
| `04_subgroups_and_sensitivity.R` | interactions, subgroups and sensitivity analyses | `subgroups_and_sensitivity.csv` |
| `05_time_and_survey_period.R` | follow-up time, survey cycles and proportional hazards | `time_and_period.csv`, `proportional_hazards.csv` |
| `06_selection_and_overlap.R` | selection of the cohort and overlap of the two groups | `selection_and_overlap.csv`, `overlap_by_risk.csv`, `overlap_by_age.csv` |
| `07_ten_year_risks.R` | standardized 5-year and 10-year risks with competing causes | `standardized_risks.csv`, `incidence_curves.csv` |
| `08_underlying_causes.R` | hazard ratio and 10-year risk for each underlying cause of death | `underlying_causes.csv` |
| `09_observed_risks.R` | observed 10-year risks by PREVENT risk, and survival at 2.5 years | `observed_risks.csv`, `survival_2_5_years.csv` |
| `10_discrimination.R` | C statistic and the PREVENT risk that matches limitation | `discrimination.csv` |
| `11_participant_characteristics.R` | characteristics, deaths by group, prevalence and grip strength | `characteristics_means.csv`, `characteristics_percentages.csv`, `deaths_by_group.csv`, `prevalence.csv`, `grip_strength.csv` |
| `12_missing_data.R` | selection of the participants and missing values | `participant_flow.csv`, `analyzed_and_excluded.csv`, `missing_by_cycle.csv`, `phq9_availability.csv` |
| `13_multiple_imputation.R` | Models 2 and 3 after multiple imputation | `multiple_imputation.csv` |
| `14_figure_1.R` to `17_figure_4.R` | Figures 1 to 4 | `figures` |
| `18_supplementary_figure_s1.R`, `19_supplementary_figure_s2.R` | Supplementary Figures S1 and S2 | `figures` |
| `20_analytic_dataset.R` | analytic dataset and data dictionary | `data/analytic_data.csv`, `data/data_dictionary.csv` |

The CSV files of scripts 03 to 13 are in `results`. Two files are not run on their own: `functions.R` holds the functions that the analysis scripts share, and `figure_functions.R` those that the figure scripts share.

## Where each table comes from

| Table | Result files |
|---|---|
| Table 1 | `characteristics_means.csv`, `characteristics_percentages.csv` |
| Table 2 | `deaths_by_group.csv`, `main_models.csv` |
| Supplementary Table S1 | `analyzed_and_excluded.csv` |
| Supplementary Table S2 | `observed_risks.csv`, `standardized_risks.csv` |
| Supplementary Table S3 | `prevalence.csv` |

## Data

- `data/raw`: the public NHANES files for 2003 to 2018 that the analysis reads (demographics, body measures, blood pressure, questionnaires, prescription medications, laboratory files and grip strength) and the 2019 public-use linked mortality files, as released by the National Center for Health Statistics.
- `data/prevent_base_coefficients.csv`: published coefficients of the base PREVENT equations (Khan et al., Circulation 2024).
- `data/cohort.rds`: all participants of the eight cycles, of every age, with the derived variables. The survey design is built on this file and then restricted to the cohort.
- `data/analytic_data.csv`: the 6,940 analyzed participants, one row each. `data/data_dictionary.csv` explains every column.

Script 02 writes `data/model_data.rds` again in every run, so that file is not stored here.

The raw files can also be downloaded from https://wwwn.cdc.gov/nchs/nhanes/ and https://www.cdc.gov/nchs/data-linkage/mortality-public.htm.

## Software

R 4.3.3 with data.table 1.14.10, haven 2.5.4, survey 4.2.1, survival 3.5.8, mice 3.16.0, ggplot2 3.4.4, patchwork 1.2.0, ragg 1.2.7 and scales 1.3.0.
