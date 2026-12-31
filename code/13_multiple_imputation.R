# Models 2 and 3 after multiple imputation of the missing covariates
# Reads data/model_data.rds
# Writes results/multiple_imputation.csv
# This script takes about 7 minutes

source("code/functions.R")
suppressPackageStartupMessages(library(mice))

people <- readRDS("data/model_data.rds")

model_2_covariates <- paste(primary_covariates, added_covariates, sep = " + ")
model_3_covariates <- paste(model_2_covariates, "phq9", sep = " + ")

# Cumulative hazard at the end of follow-up, which the imputation models use with the outcomes
cumulative_hazard <- function(followup, event) {
  curve <- survfit(Surv(followup, event) ~ 1)
  approx(curve$time, curve$cumhaz, followup, rule = 2, method = "constant")$y
}

# Twenty data sets with the missing covariates imputed
impute_covariates <- function(data, seed) {
  variables <- data[, .(
    limitation,
    risk_spline1, risk_spline2, risk_spline3,
    age_spline1, age_spline2, age_spline3,
    female,
    race_ethnicity,
    education,
    income_ratio,
    smoking,
    lung_disease = factor(lung_disease),
    cancer = factor(cancer),
    phq9,
    arthritis = factor(arthritis),
    adl_limitation = factor(adl_limitation),
    log_weight = log(exam_weight),
    cycle = factor(cycle),
    cardiovascular_death = factor(cardiovascular_death),
    noncardiovascular_death = factor(noncardiovascular_death),
    cardiovascular_hazard = cumulative_hazard(followup_years, cardiovascular_death),
    noncardiovascular_hazard = cumulative_hazard(followup_years, noncardiovascular_death)
  )]
  mice(variables, m = 20, maxit = 10, seed = seed, printFlag = FALSE)
}

# Log hazard ratio and its variance in one imputed data set, with the full survey design
fit_one <- function(number, imputed, data, outcome, covariates) {
  values <- complete(imputed, number)
  filled <- copy(people)
  rows <- match(data$SEQN, filled$SEQN)
  for (variable in c("education", "smoking", "income_ratio", "phq9")) {
    set(filled, rows, variable, values[[variable]])
  }
  for (variable in c("lung_disease", "cancer")) {
    set(filled, rows, variable, as.numeric(as.character(values[[variable]])))
  }
  filled[, included := SEQN %in% data$SEQN]
  design <- subset(survey_design(filled), included)
  model <- fit_cox(outcome, "limitation", covariates, design)
  data.table(
    log_hr = coef(model)[["limitation"]],
    variance = vcov(model)["limitation", "limitation"],
    participants = model$n,
    deaths = model$nevent,
    design_df = degf(design)
  )
}

# Results of the twenty data sets combined with Rubin's rules
pool_model <- function(imputed, data, sample, model, covariates, outcome) {
  fits <- rbindlist(lapply(1:20, fit_one, imputed, data, outcome, covariates))
  pooled <- pool.scalar(fits$log_hr, fits$variance, n = fits$design_df[1] + 1, k = 1)
  critical <- qt(0.975, pooled$df)
  data.table(
    sample = sample,
    model = model,
    outcome = outcome,
    participants = fits$participants[1],
    deaths = fits$deaths[1],
    hr = exp(pooled$qbar),
    lower = exp(pooled$qbar - critical * sqrt(pooled$t)),
    upper = exp(pooled$qbar + critical * sqrt(pooled$t)),
    missing_information = pooled$fmi
  )
}

run_sample <- function(sample, data, seed) {
  imputed <- impute_covariates(data, seed)
  rbindlist(lapply(main_outcomes, function(outcome) {
    rbind(
      pool_model(imputed, data, sample, "Model 2", model_2_covariates, outcome),
      pool_model(imputed, data, sample, "Model 3", model_3_covariates, outcome)
    )
  }))
}

# The PHQ-9 was used from 2005 onward, so Model 3 is also fitted in those cycles alone
cohort <- people[analyzed == TRUE]
results <- rbind(
  run_sample("All cycles", cohort, seed = 20261224),
  run_sample("Cycles 2005 to 2018", cohort[cycle >= 2005], seed = 20261231)
)
fwrite(results, "results/multiple_imputation.csv")
print(results)
