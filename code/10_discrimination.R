# C statistic for cardiovascular death without and with mobility limitation
# Reads data/model_data.rds
# Writes results/discrimination.csv

source("code/functions.R")

people <- readRDS("data/model_data.rds")
replicates <- jackknife_weights(people)
critical <- qt(0.975, degf(subset(survey_design(people), analyzed)))
cohort <- people[analyzed == TRUE]

c_statistic <- function(covariates, data) {
  formula <- as.formula(paste("Surv(followup_years, cardiovascular_death) ~", covariates))
  model <- coxph(formula, data = data, weights = weight)
  concordance(model, ymax = 10)$concordance
}

statistics <- function(weights) {
  data <- copy(cohort)
  data[, weight := weights]
  data <- data[weight > 0]
  without <- c_statistic(primary_covariates, data)
  with <- c_statistic(paste("limitation", primary_covariates, sep = " + "), data)
  c(without, with, with - without)
}
estimates <- statistics(cohort$exam_weight)
standard_errors <- jackknife_se(
  estimates,
  replicate_statistic(statistics, replicates$weights),
  replicates$scale
)
margins <- critical * standard_errors

results <- data.table(
  measure = c(
    "C statistic, PREVENT risk, age and sex",
    "C statistic, mobility limitation added",
    "Change in C statistic"
  ),
  estimate = estimates,
  lower = estimates - margins,
  upper = estimates + margins
)
fwrite(results, "results/discrimination.csv")
print(results)
