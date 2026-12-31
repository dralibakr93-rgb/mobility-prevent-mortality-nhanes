# Main cause-specific hazard ratios for mobility limitation
# Reads data/model_data.rds
# Writes results/main_models.csv

source("code/functions.R")

people <- readRDS("data/model_data.rds")
full_design <- survey_design(people)
cohort_design <- subset(full_design, analyzed)

# Primary model, with death from any cause as an additional outcome
primary <- compare_limitation(
  "Primary model", cohort_design,
  outcomes = c(main_outcomes, "any_death")
)

# E-value of the primary cardiovascular hazard ratio and of its lower limit
e_value <- function(hr) hr + sqrt(hr * (hr - 1))
primary_cvd <- primary[outcome == "cardiovascular_death"]
print(primary_cvd[, .(e_value = e_value(hr), e_value_lower_limit = e_value(lower))])

# Without PREVENT risk
age_sex_only <- compare_limitation(
  "Age and sex only", cohort_design,
  covariates = paste(age_terms, "female", sep = " + ")
)

# Degree of difficulty, activity that is difficult, and any difficulty walking
compare_categories <- function(analysis, exposure, terms) {
  rows <- lapply(main_outcomes, function(outcome) {
    model <- fit_cox(outcome, exposure, primary_covariates, cohort_design)
    rbindlist(lapply(terms, function(term) {
      hazard_ratio(model, term, analysis, outcome, cohort_design)
    }))
  })
  rbindlist(rows)
}

degree <- compare_categories("Degree of difficulty", "degree", c("degreeSome", "degreeSevere"))
trend <- compare_categories("Trend over degrees", "degree_score", "degree_score")
activity_terms <- paste0("activity", c("Stairs", "Walking", "Both", "Equipment"))
activity <- compare_categories("Activity that is difficult", "activity", activity_terms)
walking <- compare_categories("Any difficulty walking", "walking_difficulty", "walking_difficulty")

# Models 2 and 3, and the smaller models in the same participants
model_2_covariates <- paste(primary_covariates, added_covariates, sep = " + ")
model_3_covariates <- paste(model_2_covariates, "phq9", sep = " + ")
model_2_design <- subset(
  cohort_design,
  !is.na(education) & !is.na(income_ratio) & !is.na(smoking) & !is.na(lung_disease) & !is.na(cancer)
)
model_3_design <- subset(model_2_design, !is.na(phq9))

further_adjustment <- rbind(
  compare_limitation("Primary model, Model 2 participants", model_2_design),
  compare_limitation("Model 2", model_2_design, model_2_covariates),
  compare_limitation("Primary model, Model 3 participants", model_3_design),
  compare_limitation("Model 2, Model 3 participants", model_3_design, model_2_covariates),
  compare_limitation("Model 3", model_3_design, model_3_covariates)
)

# Ratio of the noncardiovascular to the cardiovascular hazard ratio
# Each participant enters twice, once for each cause, with separate coefficients and hazards
stacked <- rbind(
  copy(people)[, `:=`(event = cardiovascular_death, other_cause = 0)],
  copy(people)[, `:=`(event = noncardiovascular_death, other_cause = 1)]
)
stacked_design <- subset(survey_design(stacked), analyzed)
stacked_model <- svycoxph(
  as.formula(paste0(
    "Surv(followup_years, event) ~ (limitation + ", primary_covariates, ") * other_cause",
    " - other_cause + strata(other_cause)"
  )),
  design = stacked_design
)
ratio <- hazard_ratio(
  stacked_model, "limitation:other_cause",
  "Noncardiovascular to cardiovascular ratio", "both", stacked_design
)
ratio[, participants := nrow(cohort_design)]

models <- rbind(primary, age_sex_only, degree, trend, activity, walking, further_adjustment, ratio)
fwrite(models, "results/main_models.csv")
show_hazard_ratios(models)
