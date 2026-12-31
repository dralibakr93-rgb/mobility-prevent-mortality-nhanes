# Standardized risks of cardiovascular and noncardiovascular death with competing causes
# Everyone in the cohort is given no limitation and then limitation, with all else unchanged
# Reads data/model_data.rds
# Writes results/standardized_risks.csv and results/incidence_curves.csv

source("code/functions.R")

people <- readRDS("data/model_data.rds")
replicates <- jackknife_weights(people)
critical <- qt(0.975, degf(subset(survey_design(people), analyzed)))
cohort <- people[analyzed == TRUE]
times <- death_times(cohort)

covariate_names <- c(paste0("risk_spline", 1:3), paste0("age_spline", 1:3), "female")
covariates <- as.matrix(cohort[, covariate_names, with = FALSE])

# Hazards of one cause in adults without (1) and with (2) limitation
# separate_baselines: each group has its own baseline hazard, so hazards need not be proportional
# fit_until: the coefficients use follow-up up to this year only
group_hazards <- function(event, weights, separate_baselines, fit_until) {
  used <- weights > 0
  followup <- pmin(cohort$followup_years, fit_until)
  counted <- event * (cohort$followup_years <= fit_until)
  outcome <- Surv(followup[used], counted[used])
  if (separate_baselines) {
    model <- coxph(
      outcome ~ covariates[used, ] + strata(cohort$limitation[used]),
      weights = weights[used]
    )
    covariate_effects <- coef(model)
    limitation_effect <- 0
  } else {
    model <- coxph(
      outcome ~ cohort$limitation[used] + covariates[used, ],
      weights = weights[used]
    )
    covariate_effects <- coef(model)[-1]
    limitation_effect <- coef(model)[1]
  }
  relative_hazard <- exp(drop(covariates %*% covariate_effects))
  baselines <- lapply(0:1, function(group) {
    group_weights <- weights
    if (separate_baselines) group_weights <- weights * (cohort$limitation == group)
    hazard <- breslow_hazard(
      event, cohort$followup_years,
      relative_hazard * exp(limitation_effect * cohort$limitation),
      group_weights, times
    )
    exp(limitation_effect * group) * hazard
  })
  list(relative_hazard = relative_hazard, baselines = baselines)
}

# Cumulative incidence of both causes at every death time, for one group
group_curve <- function(cause_hazards, group, weights) {
  cumulative_incidence(
    lapply(cause_hazards, function(cause) cause$relative_hazard),
    lapply(cause_hazards, function(cause) cause$baselines[[group]]),
    weights,
    curve = TRUE
  )
}

# Risks at 5 and 10 years, their differences, and the share of deaths from other causes
labels <- data.table(
  measure = c(
    rep("Cardiovascular death", 3),
    rep("Noncardiovascular death", 3),
    rep("Death from any cause", 3),
    rep("Noncardiovascular share of deaths", 4)
  ),
  group = c(
    rep(c("No limitation", "Limitation", "Difference"), 4),
    "Excess deaths"
  )
)
summary_labels <- rbind(data.table(years = 5, labels), data.table(years = 10, labels))

summarize_risks <- function(weights, separate_baselines = FALSE, fit_until = Inf) {
  cause_hazards <- lapply(main_outcomes, function(outcome) {
    group_hazards(cohort[[outcome]], weights, separate_baselines, fit_until)
  })
  without <- group_curve(cause_hazards, 1, weights)
  with <- group_curve(cause_hazards, 2, weights)
  at_year <- function(year) {
    row <- findInterval(year, times)
    cvd <- c(without[row, 1], with[row, 1])
    other <- c(without[row, 2], with[row, 2])
    all <- cvd + other
    share <- other / all
    c(
      cvd, diff(cvd),
      other, diff(other),
      all, diff(all),
      share, diff(share), diff(other) / diff(all)
    )
  }
  c(at_year(5), at_year(10))
}

all_versions <- function(weights) {
  c(
    summarize_risks(weights),
    summarize_risks(weights, separate_baselines = TRUE),
    summarize_risks(weights, fit_until = 10)
  )
}
estimates <- all_versions(cohort$exam_weight)
standard_errors <- jackknife_se(
  estimates,
  replicate_statistic(all_versions, replicates$weights),
  replicates$scale
)
versions <- c("Primary", "Separate baseline hazards", "Follow-up to 10 years")
risks <- rbindlist(lapply(versions, function(version) data.table(version, summary_labels)))
risks[, estimate := estimates]
risks[, se := standard_errors]

# Risks by degree of difficulty at 10 years, from a model with two indicators
degree_predictors <- cbind(
  some = as.integer(cohort$degree == "Some"),
  severe = as.integer(cohort$degree == "Severe"),
  covariates
)
risks_by_degree <- function(weights) {
  cause_models <- lapply(main_outcomes, function(outcome) {
    fit_cause(cohort[[outcome]], degree_predictors, cohort, weights, times)
  })
  c(
    standardized_risk(cause_models, degree_predictors, c(1, 0), weights),
    standardized_risk(cause_models, degree_predictors, c(0, 1), weights)
  )
}
degree_estimate <- risks_by_degree(cohort$exam_weight)
degree_se <- jackknife_se(
  degree_estimate,
  replicate_statistic(risks_by_degree, replicates$weights),
  replicates$scale
)
risks <- rbind(risks, data.table(
  version = "Degree of difficulty",
  years = 10,
  measure = c("Cardiovascular death", "Noncardiovascular death"),
  group = rep(c("Some difficulty", "Severe difficulty"), each = 2),
  estimate = degree_estimate,
  se = degree_se
))

# Differences and the share of the excess deaths have symmetric intervals
symmetric <- risks$group %in% c("Difference", "Excess deaths")
interval <- logit_interval(risks$estimate, risks$se, critical)
risks[, lower := fifelse(symmetric, estimate - critical * se, interval$lower)]
risks[, upper := fifelse(symmetric, estimate + critical * se, interval$upper)]
fwrite(risks, "results/standardized_risks.csv")
print(risks[years == 10, .(
  version, measure, group,
  percent = sprintf("%.1f (%.1f to %.1f)", 100 * estimate, 100 * lower, 100 * upper)
)], nrows = 50)

# Curves of the primary analysis, every quarter of a year
grid <- seq(0, 10, by = 0.25)
incidence_on_grid <- function(weights) {
  cause_hazards <- lapply(main_outcomes, function(outcome) {
    group_hazards(cohort[[outcome]], weights, separate_baselines = FALSE, fit_until = Inf)
  })
  position <- findInterval(grid, times) + 1
  curves <- lapply(1:2, function(group) {
    rbind(0, group_curve(cause_hazards, group, weights))[position, ]
  })
  unlist(curves)
}
curve_estimate <- incidence_on_grid(cohort$exam_weight)
curve_se <- jackknife_se(
  curve_estimate,
  replicate_statistic(incidence_on_grid, replicates$weights),
  replicates$scale
)
curves <- CJ(
  group = c("No limitation", "Limitation"),
  outcome = main_outcomes,
  years = grid,
  sorted = FALSE
)
curves[, estimate := curve_estimate]
curves[, lower := pmax(0, curve_estimate - critical * curve_se)]
curves[, upper := curve_estimate + critical * curve_se]
fwrite(curves, "results/incidence_curves.csv")
