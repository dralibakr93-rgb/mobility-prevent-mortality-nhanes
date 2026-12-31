# Selection of the cohort and overlap of adults with and without limitation
# Reads data/model_data.rds
# Writes results/selection_and_overlap.csv, results/overlap_by_risk.csv and
# results/overlap_by_age.csv

source("code/functions.R")

people <- readRDS("data/model_data.rds")
full_design <- survey_design(people)
cohort <- people[analyzed == TRUE]

# All eligible adults with known limitation and follow-up, adjusted for age and sex only
people[, known := eligible & linkage_eligible %in% 1 & !is.na(followup_months) & !is.na(limitation)]
all_eligible <- compare_limitation(
  "Age and sex only, all eligible adults",
  subset(survey_design(people), known),
  covariates = paste(age_terms, "female", sep = " + ")
)

# Any body mass index, which the equation for total cardiovascular disease does not use
any_bmi <- compare_limitation(
  "Any body mass index",
  subset(
    full_design,
    eligible & inputs_complete & inputs_in_range_except_bmi & linked & !is.na(limitation)
  )
)

# Weights for the chance of being analyzed; missing values form a category of their own
with_unknown <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- "Unknown"
  x
}
candidates <- people[known == TRUE, .(
  SEQN,
  analyzed,
  exam_weight,
  followup_years,
  degree,
  ending = fcase(
    cardiovascular_death == 1, "Cardiovascular death",
    noncardiovascular_death == 1, "Other death",
    default = "Alive"
  ),
  age_spline1, age_spline2, age_spline3,
  female,
  race_ethnicity,
  education = with_unknown(education),
  income = with_unknown(cut(income_ratio, c(0, 1.3, 3.5, Inf), right = FALSE)),
  smoking = with_unknown(smoking),
  hospital_stay = with_unknown(hospital_stay),
  arthritis = with_unknown(arthritis),
  cancer = with_unknown(cancer),
  lung_disease = with_unknown(lung_disease),
  diabetes = with_unknown(diabetes),
  cycle = factor(cycle)
)]
selection_model <- glm(
  analyzed ~ degree * ending + age_spline1 + age_spline2 + age_spline3 + female +
    race_ethnicity + education + income + smoking + hospital_stay + arthritis + cancer +
    lung_disease + diabetes + cycle + log(followup_years),
  data = candidates, family = binomial
)
candidates[, chance := fitted(selection_model)]
people[, selection_weight := exam_weight]
people[candidates[analyzed == TRUE], on = "SEQN", selection_weight := i.exam_weight / i.chance]
weighted_for_selection <- compare_limitation(
  "Weighted for the chance of being analyzed",
  subset(survey_design(people, weights = ~selection_weight), analyzed)
)

# Comparable participants in the other group: same sex, age within 2 years, and
# PREVENT risk within 2 percentage points
cohort[, risk_percent := 100 * risk_total_cvd]
count_comparable <- function(i) {
  sum(
    cohort$limitation != cohort$limitation[i] &
      cohort$female == cohort$female[i] &
      abs(cohort$age - cohort$age[i]) <= 2 &
      abs(cohort$risk_percent - cohort$risk_percent[i]) <= 2
  )
}
cohort[, comparable := vapply(seq_len(.N), count_comparable, integer(1))]

summarize_overlap <- function(group, risk_group) {
  group[, .(
    risk_group = risk_group,
    participants = .N,
    median_comparable = as.numeric(median(comparable)),
    fifth_percentile = as.numeric(quantile(comparable, 0.05)),
    fewer_than_10 = sum(comparable < 10),
    none = sum(comparable == 0)
  )]
}
limited <- cohort[limitation == 1]
overlap_by_risk <- rbind(
  summarize_overlap(limited[risk_percent < 7.5], "<7.5%"),
  summarize_overlap(limited[risk_percent >= 7.5 & risk_percent < 15], "7.5% to <15%"),
  summarize_overlap(limited[risk_percent >= 15], ">=15%"),
  summarize_overlap(limited, "All")
)
fwrite(overlap_by_risk, "results/overlap_by_risk.csv")
print(overlap_by_risk)

# Model restricted to participants who have at least 10 comparable participants
people[, enough_comparable := SEQN %in% cohort[comparable >= 10, SEQN]]
enough_overlap <- compare_limitation(
  "At least 10 comparable participants in the other group",
  subset(survey_design(people), analyzed & enough_comparable)
)

results <- rbind(all_eligible, any_bmi, weighted_for_selection, enough_overlap)
fwrite(results, "results/selection_and_overlap.csv")
show_hazard_ratios(results)

# Share with limitation by sex, age and PREVENT risk
cohort[, age_group := cut(
  age, c(60, 65, 70, 75, 80), right = FALSE,
  labels = c("60 to 64", "65 to 69", "70 to 74", "75 to 79")
)]
cohort[, risk_group := cut(
  risk_percent, c(0, 7.5, 15, 25, 100), right = FALSE,
  labels = c("<7.5%", "7.5 to <15%", "15 to <25%", ">=25%")
)]
all_cells <- CJ(
  sex = c("Men", "Women"),
  age_group = levels(cohort$age_group),
  risk_group = levels(cohort$risk_group),
  sorted = FALSE
)
cohort[, sex := ifelse(female == 1, "Women", "Men")]
observed <- cohort[, .(
  participants = .N,
  with_limitation = sum(limitation),
  percent = 100 * weighted.mean(limitation, exam_weight)
), by = .(sex, age_group, risk_group)]
overlap_by_age <- merge(
  all_cells, observed,
  by = c("sex", "age_group", "risk_group"), all.x = TRUE, sort = FALSE
)
overlap_by_age[is.na(participants), `:=`(participants = 0, with_limitation = 0)]
fwrite(overlap_by_age, "results/overlap_by_age.csv")
