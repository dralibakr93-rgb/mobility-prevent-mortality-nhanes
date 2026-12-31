# Characteristics of the participants, deaths by group, prevalence and grip strength
# Reads data/model_data.rds
# Writes results/characteristics_means.csv, results/characteristics_percentages.csv,
# results/deaths_by_group.csv, results/prevalence.csv and results/grip_strength.csv

source("code/functions.R")

people <- readRDS("data/model_data.rds")
people[, severe_difficulty := as.integer(degree == "Severe")]
cohort <- people[analyzed == TRUE]

# Weighted means and standard deviations without and with limitation
weighted_mean_sd <- function(variable, group) {
  members <- cohort[limitation == group & !is.na(cohort[[variable]])]
  x <- members[[variable]]
  mean <- weighted.mean(x, members$exam_weight)
  sd <- sqrt(weighted.mean((x - mean)^2, members$exam_weight))
  c(mean, sd)
}
cohort[, risk_total_cvd_percent := 100 * risk_total_cvd]
cohort[, risk_ascvd_percent := 100 * risk_ascvd]
continuous <- c(
  "Age, years" = "age",
  "Family income to poverty ratio" = "income_ratio",
  "Systolic blood pressure, mm Hg" = "systolic_bp",
  "Total cholesterol, mg/dL" = "total_cholesterol",
  "HDL cholesterol, mg/dL" = "hdl_cholesterol",
  "Body mass index, kg/m2" = "bmi",
  "Estimated GFR, mL/min/1.73 m2" = "egfr",
  "PREVENT 10-year risk of total CVD, %" = "risk_total_cvd_percent",
  "PREVENT 10-year risk of ASCVD, %" = "risk_ascvd_percent"
)
means <- rbindlist(lapply(names(continuous), function(label) {
  variable <- continuous[[label]]
  without <- weighted_mean_sd(variable, 0)
  with <- weighted_mean_sd(variable, 1)
  data.table(
    characteristic = label,
    mean_without_limitation = without[1],
    sd_without_limitation = without[2],
    mean_with_limitation = with[1],
    sd_with_limitation = with[2],
    standardized_difference = (with[1] - without[1]) / sqrt((without[2]^2 + with[2]^2) / 2),
    missing = sum(is.na(cohort[[variable]]))
  )
}))
fwrite(means, "results/characteristics_means.csv")
print(means)

# Numbers and weighted percentages without and with limitation
# Two participants who did not know about a hospital stay count as no
categories <- cohort[, .(
  "Women" = female == 1,
  "Non-Hispanic White" = race_ethnicity == "White",
  "Non-Hispanic Black" = race_ethnicity == "Black",
  "Hispanic" = race_ethnicity == "Hispanic",
  "Other race or ethnicity" = race_ethnicity == "Other",
  "Below high school" = education == "Below high school",
  "High school" = education == "High school",
  "Beyond high school" = education == "Beyond high school",
  "Never smoked" = smoking == "Never",
  "Former smoker" = smoking == "Former",
  "Current smoker" = smoking == "Current",
  "Diabetes" = diabetes == 1,
  "Blood pressure medication" = bp_medication == 1,
  "Statin" = statin == 1,
  "Arthritis" = arthritis == 1,
  "Chronic lung disease" = lung_disease == 1,
  "Cancer history" = cancer == 1,
  "PHQ-9 score of 10 or higher" = phq9 >= 10,
  "Hospital stay in past year" = hospital_stay %in% 1,
  "Limitation in activities of daily living" = adl_limitation == 1,
  "Limitation in instrumental activities" = iadl_limitation == 1
)]
percentages <- rbindlist(lapply(names(categories), function(label) {
  has_it <- categories[[label]]
  without <- cohort$limitation == 0 & !is.na(has_it)
  with <- cohort$limitation == 1 & !is.na(has_it)
  share_without <- weighted.mean(has_it[without], cohort$exam_weight[without])
  share_with <- weighted.mean(has_it[with], cohort$exam_weight[with])
  spread <- sqrt((share_without * (1 - share_without) + share_with * (1 - share_with)) / 2)
  data.table(
    characteristic = label,
    n_without_limitation = sum(has_it[without]),
    percent_without_limitation = 100 * share_without,
    n_with_limitation = sum(has_it[with]),
    percent_with_limitation = 100 * share_with,
    standardized_difference = (share_with - share_without) / spread,
    missing = sum(is.na(has_it))
  )
}))
fwrite(percentages, "results/characteristics_percentages.csv")
print(percentages)

# Participants and deaths by limitation, degree and activity
count_by <- function(variable) {
  counts <- cohort[, .(
    participants = .N,
    cardiovascular_deaths = sum(cardiovascular_death),
    noncardiovascular_deaths = sum(noncardiovascular_death)
  ), keyby = c(variable)]
  setnames(counts, variable, "level")
  counts[, level := as.character(level)]
  data.table(variable = variable, counts)
}
deaths_by_group <- rbind(count_by("limitation"), count_by("degree"), count_by("activity"))
fwrite(deaths_by_group, "results/deaths_by_group.csv")
print(deaths_by_group)

# Prevalence with exact (Korn and Graubard) intervals, and the number of US adults
estimate_prevalence <- function(group, measure, design) {
  variable <- if (measure == "Any limitation") "limitation" else "severe_difficulty"
  members <- design$variables[[variable]]
  formula <- as.formula(paste0("~", variable))
  proportion <- svyciprop(formula, design, method = "beta", df = degf(design))
  adults <- svytotal(formula, design)
  data.table(
    group = group,
    measure = measure,
    participants = length(members),
    with_difficulty = sum(members),
    percent = 100 * as.numeric(proportion),
    lower = 100 * confint(proportion)[1],
    upper = 100 * confint(proportion)[2],
    adults_millions = as.numeric(adults) / 1e6
  )
}

# The last two cycles stand for the whole population, so their weights are multiplied by 4
cohort_design <- subset(survey_design(people), analyzed)
people[, recent_weight := exam_weight * 4]
recent_design <- subset(
  survey_design(people, weights = ~recent_weight),
  analyzed & cycle >= 2015
)

groups <- list(
  "All" = cohort_design,
  "Men" = subset(cohort_design, female == 0),
  "Women" = subset(cohort_design, female == 1),
  "Age 60 to 69 years" = subset(cohort_design, age < 70),
  "Age 70 to 79 years" = subset(cohort_design, age >= 70),
  "Cycles 2015 to 2018" = recent_design,
  "Total CVD risk <7.5%" = subset(cohort_design, risk_total_cvd < 0.075),
  "Total CVD risk 7.5% to <15%" = subset(
    cohort_design, risk_total_cvd >= 0.075 & risk_total_cvd < 0.15
  ),
  "Total CVD risk >=15%" = subset(cohort_design, risk_total_cvd >= 0.15),
  "ASCVD risk <3%" = subset(cohort_design, risk_ascvd < 0.03),
  "ASCVD risk 3% to <5%" = subset(cohort_design, risk_ascvd >= 0.03 & risk_ascvd < 0.05),
  "ASCVD risk 5% to <10%" = subset(cohort_design, risk_ascvd >= 0.05 & risk_ascvd < 0.10),
  "ASCVD risk >=10%" = subset(cohort_design, risk_ascvd >= 0.10)
)
prevalence <- rbindlist(lapply(names(groups), function(name) {
  design <- groups[[name]]
  no_statin <- subset(design, statin == 0)
  rbind(
    estimate_prevalence(name, "Any limitation", design),
    estimate_prevalence(name, "Severe difficulty", design),
    estimate_prevalence(paste0(name, ", no statin"), "Any limitation", no_statin)
  )
}))
fwrite(prevalence, "results/prevalence.csv")
print(prevalence)

# Grip strength by degree of difficulty in 2011 to 2014, adjusted for age, sex and height
grip_design <- subset(cohort_design, !is.na(grip_strength))
grip_model <- svyglm(grip_strength ~ degree + age + female + height, design = grip_design)
grip_terms <- c("degreeSome", "degreeSevere")
grip_interval <- confint(grip_model, ddf = degf(grip_design))[grip_terms, ]
grip <- data.table(
  degree = c("Some", "Severe"),
  participants = sapply(c("Some", "Severe"), function(x) sum(grip_design$variables$degree == x)),
  difference_kg = coef(grip_model)[grip_terms],
  lower = grip_interval[, 1],
  upper = grip_interval[, 2]
)
fwrite(grip, "results/grip_strength.csv")
print(grip)
