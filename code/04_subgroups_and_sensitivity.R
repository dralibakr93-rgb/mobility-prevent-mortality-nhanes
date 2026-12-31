# Interactions, subgroups and sensitivity analyses of the primary model
# Reads data/model_data.rds
# Writes results/subgroups_and_sensitivity.csv

source("code/functions.R")

people <- readRDS("data/model_data.rds")
full_design <- survey_design(people)
cohort_design <- subset(full_design, analyzed)
cohort <- cohort_design$variables

# Part of the cohort for which a condition is known to be true
keep_if <- function(condition) cohort_design[which(condition), ]

# Interactions, tested one at a time
interactions <- rbind(
  test_interaction("Interaction: sex", "female", cohort_design),
  test_interaction("Interaction: age 70 to 79 years", "age_70_or_older", cohort_design),
  test_interaction("Interaction: smoking history", "ever_smoked", cohort_design),
  test_interaction(
    "Interaction: PREVENT risk, per logit", "logit_risk_centered",
    cohort_design, main_effect = FALSE
  )
)

# Subgroups; within an age group, age is linear
without_sex <- paste(risk_terms, age_terms, sep = " + ")
linear_age <- paste(risk_terms, "age", "female", sep = " + ")
subgroups <- rbind(
  compare_limitation("Men", keep_if(cohort$female == 0), without_sex),
  compare_limitation("Women", keep_if(cohort$female == 1), without_sex),
  compare_limitation("Age 60 to 69 years", keep_if(cohort$age < 70), linear_age),
  compare_limitation("Age 70 to 79 years", keep_if(cohort$age >= 70), linear_age),
  compare_limitation("Never smoked", keep_if(cohort$ever_smoked == 0)),
  compare_limitation("Former or current smoking", keep_if(cohort$ever_smoked == 1))
)

# Participants excluded because of illness or treatment
no_illness <- cohort$cancer == 0 & cohort$lung_disease == 0 & cohort$hospital_stay == 0
exclusions <- rbind(
  compare_limitation("Arthritis excluded", keep_if(cohort$arthritis == 0)),
  compare_limitation(
    "Limitation from musculoskeletal causes only excluded",
    keep_if(!cohort$limitation_musculoskeletal_only)
  ),
  compare_limitation("Cancer excluded", keep_if(cohort$cancer == 0)),
  compare_limitation("Chronic lung disease excluded", keep_if(cohort$lung_disease == 0)),
  compare_limitation("Hospital stay in past year excluded", keep_if(cohort$hospital_stay == 0)),
  compare_limitation("Cancer, lung disease or hospital stay excluded", keep_if(no_illness)),
  compare_limitation("Statin use excluded", keep_if(cohort$statin == 0))
)

# Other covariates and other forms of PREVENT risk
adjust_for <- function(name) {
  splines <- paste0(name, 1:3, collapse = " + ")
  paste(splines, age_terms, "female", sep = " + ")
}
with_bmi <- paste(primary_covariates, "bmi_spline1 + bmi_spline2 + bmi_spline3", sep = " + ")
limited_design <- subset(full_design, eligible & inputs_complete & linked & !is.na(limitation))
other_covariates <- rbind(
  compare_limitation("Body mass index added", cohort_design, with_bmi),
  compare_limitation("PREVENT risk of ASCVD", cohort_design, adjust_for("ascvd_spline")),
  compare_limitation(
    "PREVENT risk of heart failure", cohort_design,
    adjust_for("heart_failure_spline")
  ),
  compare_limitation(
    "Inputs outside the PREVENT ranges set to the limit", limited_design,
    adjust_for("limited_risk_spline")
  )
)

# Age instead of follow-up time as the time scale
people[, age_at_end := age + followup_years]
age_scale <- compare_limitation(
  "Age as the time scale",
  subset(survey_design(people), analyzed),
  covariates = paste(risk_terms, "female", sep = " + "),
  start = "age", time = "age_at_end"
)

# Diabetes (7) and kidney disease (9) counted as cardiovascular causes
wider <- copy(people)
wider[, cardiovascular_death := as.integer(any_death == 1 & cause_code %in% c(1, 5, 7, 9))]
wider[, noncardiovascular_death := as.integer(any_death == 1 & cardiovascular_death == 0)]
wider_definition <- compare_limitation(
  "Diabetes and kidney deaths counted as cardiovascular",
  subset(survey_design(wider), analyzed)
)

results <- rbind(
  interactions, subgroups, exclusions, other_covariates, age_scale, wider_definition
)
fwrite(results, "results/subgroups_and_sensitivity.csv")
show_hazard_ratios(results)
