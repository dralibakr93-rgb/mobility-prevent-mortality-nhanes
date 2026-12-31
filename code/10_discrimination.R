# C statistic for cardiovascular death without and with mobility limitation, and the PREVENT risk
# at which adults without limitation have the hazard of adults with limitation at a 7.5% risk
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

matching_risk <- function(risk, data) {
  model <- coxph(
    Surv(followup_years, cardiovascular_death) ~ limitation + logit_risk,
    data = data, weights = weight
  )
  shift <- coef(model)[["limitation"]] / coef(model)[["logit_risk"]]
  plogis(qlogis(risk) + shift)
}

statistics <- function(weights) {
  data <- copy(cohort)
  data[, weight := weights]
  data <- data[weight > 0]
  without <- c_statistic(primary_covariates, data)
  with <- c_statistic(paste("limitation", primary_covariates, sep = " + "), data)
  c(without, with, with - without, matching_risk(0.075, data))
}
estimates <- statistics(cohort$exam_weight)
standard_errors <- jackknife_se(
  estimates,
  replicate_statistic(statistics, replicates$weights),
  replicates$scale
)
margins <- critical * standard_errors[1:3]
interval <- logit_interval(estimates[4], standard_errors[4], critical)

results <- data.table(
  measure = c(
    "C statistic, PREVENT risk, age and sex",
    "C statistic, mobility limitation added",
    "Change in C statistic",
    "PREVENT risk that matches limitation at 7.5%"
  ),
  estimate = estimates,
  lower = c(estimates[1:3] - margins, interval$lower),
  upper = c(estimates[1:3] + margins, interval$upper)
)
fwrite(results, "results/discrimination.csv")
print(results)
