# Hazard ratio and standardized 10-year risk for each underlying cause of death
# All other causes compete with the cause of interest
# Reads data/model_data.rds
# Writes results/underlying_causes.csv

source("code/functions.R")

people <- readRDS("data/model_data.rds")

# Codes of the public-use linked mortality file
# Influenza or pneumonia (8) and unintentional injury (4) had few deaths and stay with the rest (10)
causes <- list(
  "Heart disease" = 1,
  "Cerebrovascular disease" = 5,
  "Cancer" = 2,
  "Chronic lower respiratory disease" = 3,
  "Diabetes or kidney disease" = c(7, 9),
  "Alzheimer disease" = 6,
  "All other causes" = c(4, 8, 10)
)
columns <- paste0("cause_", seq_along(causes))
for (i in seq_along(causes)) {
  people[, (columns[i]) := as.integer(any_death == 1 & cause_code %in% causes[[i]])]
}
cohort <- people[analyzed == TRUE]

# Every death belongs to exactly one group
stopifnot(all(rowSums(cohort[, columns, with = FALSE]) == cohort$any_death))

# Cause-specific hazard ratios and numbers of deaths
cohort_design <- subset(survey_design(people), analyzed)
hazard_ratios <- compare_limitation("Primary model", cohort_design, outcomes = columns)
deaths <- function(group) {
  colSums(cohort[limitation == group, columns, with = FALSE])
}

# Standardized 10-year risks without and with limitation, their difference, and the share
# of all excess deaths
replicates <- jackknife_weights(people)
critical <- qt(0.975, degf(cohort_design))
times <- death_times(cohort)
predictor_names <- c(
  "limitation", paste0("risk_spline", 1:3), paste0("age_spline", 1:3), "female"
)
predictors <- as.matrix(cohort[, predictor_names, with = FALSE])

risks_by_cause <- function(weights) {
  cause_models <- lapply(columns, function(column) {
    fit_cause(cohort[[column]], predictors, cohort, weights, times)
  })
  without <- standardized_risk(cause_models, predictors, 0, weights)
  with <- standardized_risk(cause_models, predictors, 1, weights)
  difference <- with - without
  c(without, with, difference, difference / sum(difference))
}
estimates <- risks_by_cause(cohort$exam_weight)
standard_errors <- jackknife_se(
  estimates,
  replicate_statistic(risks_by_cause, replicates$weights),
  replicates$scale
)
estimates <- matrix(estimates, ncol = 4)
margins <- critical * matrix(standard_errors, ncol = 4)

results <- data.table(
  cause = names(causes),
  deaths_without_limitation = deaths(0),
  deaths_with_limitation = deaths(1),
  hr = hazard_ratios$hr,
  lower = hazard_ratios$lower,
  upper = hazard_ratios$upper,
  risk_without_limitation = estimates[, 1],
  risk_with_limitation = estimates[, 2],
  difference = estimates[, 3],
  difference_lower = estimates[, 3] - margins[, 3],
  difference_upper = estimates[, 3] + margins[, 3],
  share_of_excess = estimates[, 4],
  share_lower = estimates[, 4] - margins[, 4],
  share_upper = estimates[, 4] + margins[, 4]
)
fwrite(results, "results/underlying_causes.csv")
print(results[, .(
  cause, deaths_without_limitation, deaths_with_limitation,
  hazard_ratio = sprintf("%.2f (%.2f to %.2f)", hr, lower, upper),
  difference = sprintf(
    "%.2f (%.2f to %.2f)",
    100 * difference, 100 * difference_lower, 100 * difference_upper
  )
)])
