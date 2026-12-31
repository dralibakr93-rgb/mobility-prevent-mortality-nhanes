# Selection of the participants, missing values, and participants who were not analyzed
# Reads data/model_data.rds
# Writes results/participant_flow.csv, results/analyzed_and_excluded.csv,
# results/missing_by_cycle.csv and results/phq9_availability.csv

source("code/functions.R")

people <- readRDS("data/model_data.rds")
eligible <- people[eligible == TRUE]
cohort <- people[analyzed == TRUE]

# Numbers left after each step of the selection
flow <- data.table(
  step = c(
    "Examined and aged 60 to 79 years",
    "No history of cardiovascular disease",
    "PREVENT inputs complete",
    "Inputs within the PREVENT ranges",
    "Linked to death records and height measured",
    "Analyzed"
  ),
  participants = c(
    people[age >= 60 & age <= 79, .N],
    nrow(eligible),
    eligible[inputs_complete == TRUE, .N],
    eligible[inputs_complete & inputs_in_range, .N],
    eligible[inputs_complete & inputs_in_range & linked, .N],
    nrow(cohort)
  )
)
fwrite(flow, "results/participant_flow.csv")
print(flow)

# Eligible adults analyzed and not analyzed, unweighted
characteristics <- eligible[, .(
  "Age, years" = age,
  "Women" = female,
  "Non-Hispanic Black" = race_ethnicity == "Black",
  "Hispanic" = race_ethnicity == "Hispanic",
  "Below high school" = education == "Below high school",
  "Family income to poverty ratio" = income_ratio,
  "Diabetes" = diabetes,
  "Current smoking" = current_smoker,
  "Mobility limitation" = limitation,
  "Died during follow-up" = died
)]
compare_selection <- function(label) {
  x <- as.numeric(characteristics[[label]])
  analyzed <- x[eligible$analyzed & !is.na(x)]
  excluded <- x[!eligible$analyzed & !is.na(x)]
  is_share <- all(x %in% c(0, 1, NA))
  scale <- if (is_share) 100 else 1
  data.table(
    characteristic = label,
    statistic = if (is_share) "percent" else "mean",
    analyzed = scale * mean(analyzed),
    analyzed_n_or_sd = if (is_share) sum(analyzed) else sd(analyzed),
    excluded = scale * mean(excluded),
    excluded_n_or_sd = if (is_share) sum(excluded) else sd(excluded),
    standardized_difference =
      (mean(excluded) - mean(analyzed)) / sqrt((var(analyzed) + var(excluded)) / 2)
  )
}
selection <- rbindlist(lapply(names(characteristics), compare_selection))
fwrite(selection, "results/analyzed_and_excluded.csv")
print(selection)

# Missing values in each survey cycle and in all cycles
eligible[, any_input := fifelse(inputs_complete, 1, NA_real_)]
input_labels <- c(
  "At least 1 PREVENT input" = "any_input",
  "Estimated GFR" = "egfr",
  "Total cholesterol" = "total_cholesterol",
  "HDL cholesterol" = "hdl_cholesterol",
  "Systolic blood pressure" = "systolic_bp",
  "Body mass index" = "bmi",
  "Blood pressure medication" = "bp_medication",
  "Current smoking" = "current_smoker",
  "Diabetes" = "diabetes",
  "Statin use" = "statin",
  "Mobility questions" = "limitation"
)
covariate_labels <- c(
  "Family income" = "income_ratio",
  "Depressive symptoms (PHQ-9)" = "phq9",
  "Chronic lung disease" = "lung_disease",
  "Arthritis" = "arthritis",
  "Cancer history" = "cancer",
  "Education" = "education",
  "Smoking history" = "smoking"
)
count_missing <- function(data, labels, set) {
  rbindlist(lapply(names(labels), function(label) {
    is_missing <- is.na(data[[labels[[label]]]])
    by_cycle <- data[, .(
      missing = sum(is_missing[.I]),
      participants = .N
    ), keyby = .(cycle = sprintf("%d-%d", cycle, cycle + 1))]
    all_cycles <- data.table(cycle = "All", missing = sum(is_missing), participants = nrow(data))
    data.table(set = set, variable = label, rbind(by_cycle, all_cycles))
  }))
}

# The PHQ-9 was not used in the 2003 to 2004 cycle
phq9_label <- covariate_labels["Depressive symptoms (PHQ-9)"]
other_labels <- covariate_labels[covariate_labels != "phq9"]
missing <- rbind(
  count_missing(eligible, input_labels, "Eligible adults"),
  count_missing(cohort, other_labels, "Analyzed participants"),
  count_missing(cohort[cycle >= 2005], phq9_label, "Analyzed participants"),
  data.table(
    set = "Analyzed participants", variable = names(phq9_label),
    cycle = "2003-2004", missing = NA, participants = NA
  )
)
fwrite(missing, "results/missing_by_cycle.csv")
print(missing[cycle == "All"])

# Participants and cardiovascular deaths with and without a PHQ-9 score
cohort[, phq9_status := fcase(
  !is.na(phq9), "Score available",
  cycle == 2003, "Questionnaire not used",
  default = "Items unanswered"
)]
phq9_availability <- cohort[, .(
  participants = .N,
  cardiovascular_deaths = sum(cardiovascular_death)
), keyby = .(limitation, phq9_status)]
fwrite(phq9_availability, "results/phq9_availability.csv")
print(phq9_availability)
