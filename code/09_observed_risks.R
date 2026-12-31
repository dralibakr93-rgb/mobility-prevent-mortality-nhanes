# Observed 10-year risks by PREVENT risk and degree of difficulty, and survival at 2.5 years
# Reads data/model_data.rds
# Writes results/observed_risks.csv and results/survival_2_5_years.csv

source("code/functions.R")

people <- readRDS("data/model_data.rds")
replicates <- jackknife_weights(people)
critical <- qt(0.975, degf(subset(survey_design(people), analyzed)))
cohort <- people[analyzed == TRUE]
cohort[, risk_group := cut(
  risk_total_cvd, c(0, 0.075, 0.15, 1), right = FALSE,
  labels = c("<7.5%", "7.5% to <15%", ">=15%")
)]

# Weighted Aalen-Johansen risks of cardiovascular and other death at 10 years
aalen_johansen <- function(member, weights) {
  used <- which(member & weights > 0)
  used <- used[order(cohort$followup_years[used])]
  followup <- cohort$followup_years[used]
  weight <- weights[used]
  first <- !duplicated(followup)
  at_risk <- rev(cumsum(rev(weight)))[first]
  time_index <- cumsum(first)
  hazards <- sapply(main_outcomes, function(outcome) {
    rowsum(weight * cohort[[outcome]][used], time_index)[, 1] / at_risk
  })
  survival <- cumprod(1 - rowSums(hazards))
  survival_before <- c(1, survival[-length(survival)])
  early <- followup[first] <= 10
  colSums(survival_before[early] * hazards[early, , drop = FALSE])
}

# One cell for each combination of PREVENT risk and degree, with totals
cells <- CJ(
  risk_group = c(levels(cohort$risk_group), "All"),
  degree = c("None", "Some", "Severe", "Any"),
  sorted = FALSE
)
members <- lapply(seq_len(nrow(cells)), function(i) {
  group <- cells$risk_group[i]
  degree <- cells$degree[i]
  in_group <- if (group == "All") TRUE else cohort$risk_group == group
  has_degree <- if (degree == "Any") cohort$limitation == 1 else cohort$degree == degree
  in_group & has_degree
})
risks_in_cells <- function(weights) {
  unlist(lapply(members, aalen_johansen, weights = weights))
}
estimates <- risks_in_cells(cohort$exam_weight)
standard_errors <- jackknife_se(
  estimates,
  replicate_statistic(risks_in_cells, replicates$weights),
  replicates$scale
)
interval <- logit_interval(estimates, standard_errors, critical)

count_deaths <- function(member, outcome) {
  sum(cohort[[outcome]][member & cohort$followup_years <= 10])
}
risks <- cells[rep(seq_len(.N), each = 2)]
risks[, outcome := rep(main_outcomes, nrow(cells))]
risks[, participants := rep(sapply(members, sum), each = 2)]
risks[, deaths := as.vector(sapply(members, function(member) {
  sapply(main_outcomes, count_deaths, member = member)
}))]
risks[, estimate := estimates]
risks[, lower := interval$lower]
risks[, upper := interval$upper]
fwrite(risks, "results/observed_risks.csv")
print(risks[, .(
  risk_group, degree, outcome = sub("_death", "", outcome), participants, deaths,
  percent = sprintf("%.1f (%.1f to %.1f)", 100 * estimate, 100 * lower, 100 * upper)
)], nrows = 40)

# Survival at 2.5 years in adults with a 10-year risk of ASCVD of 5% or higher
survival_groups <- lapply(0:1, function(group) {
  cohort$limitation == group & cohort$risk_ascvd >= 0.05
})
survival_2_5_years <- function(weights) {
  sapply(survival_groups, function(member) {
    used <- member & weights > 0
    curve <- survfit(
      Surv(cohort$followup_years[used], cohort$any_death[used]) ~ 1,
      weights = weights[used]
    )
    summary(curve, times = 2.5)$surv
  })
}
estimates <- survival_2_5_years(cohort$exam_weight)
standard_errors <- jackknife_se(
  estimates,
  replicate_statistic(survival_2_5_years, replicates$weights),
  replicates$scale
)
survival <- data.table(
  group = c("No limitation", "Limitation"),
  participants = sapply(survival_groups, sum),
  estimate = estimates
)
survival[, c("lower", "upper") := logit_interval(estimates, standard_errors, critical)]
fwrite(survival, "results/survival_2_5_years.csv")
print(survival)
