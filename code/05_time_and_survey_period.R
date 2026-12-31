# Follow-up time, survey cycles and the proportional hazards assumption
# Reads data/model_data.rds
# Writes results/time_and_period.csv and results/proportional_hazards.csv

source("code/functions.R")

people <- readRDS("data/model_data.rds")
cohort_design <- subset(survey_design(people), analyzed)

# Follow-up limited to its first years
first_5_years <- subset(survey_design(end_followup_at(people, 5)), analyzed)
first_10_years <- subset(survey_design(end_followup_at(people, 10)), analyzed)

# Follow-up that starts 2 or 5 years after the examination
people[, two_years := 2]
people[, five_years := 5]
later_design <- subset(survey_design(people), analyzed)

followup_time <- rbind(
  compare_limitation("First 5 years only", first_5_years),
  compare_limitation("First 10 years only", first_10_years),
  compare_limitation(
    "First 2 years excluded",
    subset(later_design, followup_years > 2), start = "two_years"
  ),
  compare_limitation(
    "First 5 years excluded",
    subset(later_design, followup_years > 5), start = "five_years"
  )
)

# Survey cycle: added to the model, compared between periods, and left out one at a time
people[, late_cycle := as.integer(cycle >= 2011)]
people[, cycle_number := (cycle - 2003) / 2]
period_design <- subset(survey_design(people), analyzed)

survey_cycle <- rbind(
  compare_limitation(
    "Survey cycle added", period_design,
    paste(primary_covariates, "factor(cycle)", sep = " + ")
  ),
  compare_limitation("Cycles 2003 to 2010", subset(period_design, late_cycle == 0)),
  compare_limitation("Cycles 2011 to 2018", subset(period_design, late_cycle == 1)),
  compare_limitation(
    "Cycles 2003 to 2008, first 10 years",
    subset(first_10_years, cycle <= 2007)
  ),
  compare_limitation(
    "Cycles 2011 to 2014 excluded",
    subset(period_design, !cycle %in% c(2011, 2013))
  ),
  test_interaction("Interaction: cycles 2011 to 2018", "late_cycle", period_design),
  test_interaction("Interaction: per cycle", "cycle_number", period_design)
)
one_cycle_left_out <- rbindlist(lapply(seq(2003, 2017, by = 2), function(first_year) {
  analysis <- sprintf("Cycle %d to %d left out", first_year, first_year + 1)
  compare_limitation(analysis, subset(period_design, cycle != first_year))
}))

results <- rbind(followup_time, survey_cycle, one_cycle_left_out)
fwrite(results, "results/time_and_period.csv")
show_hazard_ratios(results)

# Proportional hazards: follow-up split by year, with terms that change with time
# Time is centered at 5 years and measured in units of 5 years
columns <- c("followup_years", main_outcomes, "limitation", paste0("risk_spline", 1:3),
             paste0("age_spline", 1:3), "female", "age", "logit_risk_centered",
             "analyzed", "cycle", "stratum", "psu", "exam_weight")
split_followup <- function(outcome, cuts) {
  formula <- as.formula(paste0("Surv(followup_years, ", outcome, ") ~ ."))
  records <- survSplit(
    formula,
    data = as.data.frame(people[, columns, with = FALSE]),
    cut = cuts, start = "start_years", episode = "interval"
  )
  as.data.table(records)
}

check_proportional_hazards <- function(outcome) {
  records <- split_followup(outcome, 1:16)
  records[, time := (interval - 0.5 - 5) / 5]
  records[, limitation_by_time := limitation * time]
  records[, risk_by_time := logit_risk_centered * time]
  records[, age_by_time := (age - 70) / 10 * time]
  records[, sex_by_time := female * time]
  design <- subset(survey_design(records), analyzed)

  # Change of the hazard ratio for limitation with time
  model <- fit_cox(
    outcome, "limitation + limitation_by_time",
    primary_covariates, design, start = "start_years"
  )
  limitation_change <- hazard_ratio(
    model, "limitation_by_time",
    "Limitation by time, per 5 years", outcome, design
  )

  # Hazard ratio for limitation when the other terms may change with time
  model <- fit_cox(
    outcome, "limitation + risk_by_time + age_by_time + sex_by_time",
    primary_covariates, design, start = "start_years"
  )
  rbind(
    limitation_change,
    hazard_ratio(model, "risk_by_time", "PREVENT risk by time", outcome, design),
    hazard_ratio(model, "age_by_time", "Age by time, per 10 years of age", outcome, design),
    hazard_ratio(model, "sex_by_time", "Sex by time", outcome, design),
    hazard_ratio(
      model, "limitation",
      "Limitation, other terms allowed to change with time", outcome, design
    )
  )
}

# Hazard ratio before 5 years and its change after 5 years
before_and_after_5_years <- function(outcome) {
  records <- split_followup(outcome, 5)
  records[, after_5_years := interval - 1]
  design <- subset(survey_design(records), analyzed)
  model <- fit_cox(
    outcome, "limitation + limitation:after_5_years",
    primary_covariates, design, start = "start_years"
  )
  rbind(
    hazard_ratio(model, "limitation", "Limitation, before 5 years", outcome, design),
    hazard_ratio(
      model, "limitation:after_5_years",
      "Limitation, change after 5 years", outcome, design
    )
  )
}

proportional_hazards <- rbind(
  rbindlist(lapply(main_outcomes, check_proportional_hazards)),
  before_and_after_5_years("cardiovascular_death")
)
proportional_hazards[, participants := nrow(cohort_design)]
fwrite(proportional_hazards, "results/proportional_hazards.csv")
show_hazard_ratios(proportional_hazards)
