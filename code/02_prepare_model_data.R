# Prepares the variables that the models use
# Reads data/cohort.rds
# Writes data/model_data.rds, one row for each examined participant of every age

source("code/functions.R")

people <- readRDS("data/cohort.rds")

# Participants with an examination weight carry the survey design
people <- people[exam_weight > 0]

# Outcomes: heart disease (1) and cerebrovascular disease (5) are cardiovascular
people[, any_death := as.integer(died %in% 1)]
people[, cardiovascular_death := as.integer(died %in% 1 & cause_code %in% c(1, 5))]
people[, noncardiovascular_death := as.integer(any_death == 1 & cardiovascular_death == 0)]

# Follow-up in years; a death in the month of the examination counts as half a month
people[, followup_years := pmax(followup_months, 0.5) / 12]
people[is.na(followup_years), followup_years := 1]

# Reference group first in every categorical variable
people[, degree := factor(degree, c("None", "Some", "Severe"))]
people[, degree_score := as.integer(degree) - 1]
people[, activity := factor(activity, c("None", "Stairs", "Walking", "Both", "Equipment"))]
people[, race_ethnicity := factor(race_ethnicity, c("White", "Black", "Hispanic", "Other"))]
people[, education := factor(
  education,
  c("Beyond high school", "High school", "Below high school")
)]
people[, smoking := factor(smoking, c("Never", "Former", "Current"))]
people[, ever_smoked := as.integer(smoking != "Never")]
people[, age_70_or_older := as.integer(age >= 70)]

# Difficulty walking, whether or not climbing stairs is also difficult
people[, walking_difficulty := fcase(
  activity %in% c("None", "Stairs"), 0,
  activity %in% c("Walking", "Both", "Equipment"), 1,
  default = NA_real_
)]

# Splines with knots at the cohort tertiles and boundaries at the cohort range
tertiles <- function(x) quantile(x, c(1/3, 2/3), na.rm = TRUE)

add_spline <- function(name, x, knots, boundaries) {
  people[, paste0(name, 1:3) := as.data.table(spline_basis(x, knots, boundaries))]
}

people[, logit_risk := qlogis(risk_total_cvd)]
people[, logit_risk_ascvd := qlogis(risk_ascvd)]
people[, logit_risk_heart_failure := qlogis(risk_heart_failure)]
cohort <- people[analyzed == TRUE]

add_spline("risk_spline", people$logit_risk, tertiles(cohort$logit_risk), range(cohort$logit_risk))
add_spline("age_spline", people$age, tertiles(cohort$age), c(60, 79))
add_spline("bmi_spline", people$bmi, tertiles(cohort$bmi), range(cohort$bmi))
add_spline(
  "ascvd_spline", people$logit_risk_ascvd,
  tertiles(cohort$logit_risk_ascvd), range(cohort$logit_risk_ascvd)
)
add_spline(
  "heart_failure_spline", people$logit_risk_heart_failure,
  tertiles(cohort$logit_risk_heart_failure), range(cohort$logit_risk_heart_failure)
)

# PREVENT risk with inputs set to the limits, on the same knots as the primary analysis
add_spline(
  "limited_risk_spline", qlogis(people$risk_total_cvd_limited),
  tertiles(cohort$logit_risk), range(cohort$logit_risk)
)

# Logit of PREVENT risk centered at the weighted cohort mean, for interactions
mean_logit_risk <- weighted.mean(cohort$logit_risk, cohort$exam_weight)
people[, logit_risk_centered := logit_risk - mean_logit_risk]

saveRDS(people, "data/model_data.rds")
print(people[analyzed == TRUE, .(
  participants = .N,
  with_limitation = sum(limitation),
  deaths = sum(any_death),
  cardiovascular_deaths = sum(cardiovascular_death),
  median_followup_years = median(followup_years)
)])
