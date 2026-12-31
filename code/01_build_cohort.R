# Builds the cohort from the public NHANES files, 2003 to 2018, and the 2019 linked mortality files
# Reads data/raw and data/prevent_base_coefficients.csv
# Writes data/cohort.rds, one row for each participant of every age

library(data.table)
library(haven)

cycles <- data.table(first_year = seq(2003, 2017, by = 2), letter = LETTERS[3:10])

read_nhanes <- function(name, letter) {
  file <- file.path("data/raw", paste0(name, "_", letter, ".xpt"))
  as.data.table(read_xpt(file))
}

# The first of several variable names that exists in a file, as a number
first_available <- function(data, ...) {
  name <- intersect(c(...), names(data))[1]
  as.numeric(data[[name]])
}

# NHANES codes yes as 1 and no as 2
yes_no <- function(x) {
  fcase(x %in% 1, 1, x %in% 2, 0, default = NA_real_)
}

# Mean systolic blood pressure after the first reading is dropped
mean_systolic <- function(readings) {
  readings <- readings[is.finite(readings) & readings > 0]
  if (length(readings) > 1) readings <- readings[-1]
  if (length(readings) == 0) return(NA_real_)
  mean(readings)
}

# Estimated glomerular filtration rate, 2021 CKD-EPI creatinine equation
estimate_gfr <- function(creatinine, age, female) {
  woman <- female == 1
  kappa <- ifelse(woman, 0.7, 0.9)
  alpha <- ifelse(woman, -0.241, -0.302)
  ratio <- creatinine / kappa
  142 * pmin(ratio, 1)^alpha * pmax(ratio, 1)^(-1.2) * 0.9938^age * ifelse(woman, 1.012, 1)
}

# Limitation in a group of activities: 1 if any is difficult, 0 if none is
any_difficulty <- function(answers) {
  difficult <- rowSums(answers >= 2 & answers <= 4, na.rm = TRUE) > 0
  none <- rowSums(answers == 1, na.rm = TRUE) == ncol(answers)
  fcase(difficult, 1, none, 0, default = NA_real_)
}

read_demographics <- function(letter, first_year) {
  demo <- read_nhanes("DEMO", letter)
  demo[, .(
    SEQN,
    cycle = first_year,
    stratum = SDMVSTRA,
    psu = SDMVPSU,
    exam_weight = WTMEC2YR / 8,
    age = RIDAGEYR,
    female = as.integer(RIAGENDR == 2),
    race_ethnicity = fcase(
      RIDRETH1 == 3, "White",
      RIDRETH1 == 4, "Black",
      RIDRETH1 %in% 1:2, "Hispanic",
      default = "Other"
    ),
    education = fcase(
      DMDEDUC2 %in% 4:5, "Beyond high school",
      DMDEDUC2 == 3, "High school",
      DMDEDUC2 %in% 1:2, "Below high school",
      default = NA_character_
    ),
    income_ratio = as.numeric(INDFMPIR)
  )]
}

read_examination <- function(letter) {
  body <- read_nhanes("BMX", letter)
  pressure <- read_nhanes("BPX", letter)
  readings <- as.matrix(pressure[, paste0("BPXSY", 1:4), with = FALSE])
  pressure[, systolic_bp := apply(readings, 1, mean_systolic)]
  merge(
    body[, .(SEQN, bmi = BMXBMI, height = BMXHT)],
    pressure[, .(SEQN, systolic_bp)],
    by = "SEQN", all = TRUE
  )
}

# Laboratory files had other names in 2003 to 2004
read_laboratory <- function(letter, first_year) {
  if (first_year == 2003) {
    lipids <- read_nhanes("L13", letter)
    chemistry <- read_nhanes("L40", letter)
  } else {
    total <- read_nhanes("TCHOL", letter)
    hdl <- read_nhanes("HDL", letter)
    lipids <- merge(total, hdl, by = "SEQN", all = TRUE)
    chemistry <- read_nhanes("BIOPRO", letter)
  }
  lipids <- lipids[, .(
    SEQN,
    total_cholesterol = LBXTC,
    hdl_cholesterol = first_available(lipids, "LBDHDD", "LBXHDD")
  )]
  chemistry <- chemistry[, .(SEQN, creatinine = LBXSCR)]
  # Recalibration that NHANES gives for creatinine measured in 2005 to 2006
  if (first_year == 2005) chemistry[, creatinine := 0.978 * creatinine - 0.016]
  merge(lipids, chemistry, by = "SEQN", all = TRUE)
}

# A statin in the prescription medication record; participants without a record stay missing
read_statin_use <- function(letter) {
  drugs <- read_nhanes("RXQ_RX", letter)
  drugs[, name := toupper(trimws(RXDDRUG))]
  drugs[, is_statin := grepl("STATIN", name) & !grepl("NYSTATIN|CILASTATIN|PENTOSTATIN", name)]
  drugs[, .(statin = as.numeric(any(is_statin))), by = SEQN]
}

read_health_questions <- function(letter) {
  diabetes <- read_nhanes("DIQ", letter)
  diabetes[, tablets := first_available(diabetes, "DIQ070", "DID070")]
  diabetes <- diabetes[, .(SEQN, diabetes = fcase(
    DIQ010 %in% 1 | DIQ050 %in% 1 | tablets %in% 1, 1,
    DIQ010 %in% 2:3, 0,
    default = NA_real_
  ))]

  pressure <- read_nhanes("BPQ", letter)[, .(SEQN, bp_medication = fcase(
    BPQ050A %in% 1, 1,
    BPQ050A %in% 2, 0,
    is.na(BPQ050A) & (BPQ020 %in% 2 | BPQ040A %in% 2), 0,
    default = NA_real_
  ))]

  smoking <- read_nhanes("SMQ", letter)[, .(SEQN, smoking = fcase(
    SMQ020 == 2, "Never",
    SMQ020 == 1 & SMQ040 == 3, "Former",
    SMQ020 == 1 & SMQ040 %in% 1:2, "Current",
    default = NA_character_
  ))]

  # Heart failure, coronary heart disease, angina, heart attack and stroke, all answered no
  conditions <- read_nhanes("MCQ", letter)
  heart_questions <- as.matrix(conditions[, paste0("MCQ160", LETTERS[2:6]), with = FALSE])
  conditions[, no_cvd_reported := rowSums(heart_questions == 2, na.rm = TRUE) == 5]
  if (!"MCQ160O" %in% names(conditions)) conditions[, MCQ160O := NA_real_]
  conditions <- conditions[, .(
    SEQN,
    no_cvd_reported,
    arthritis = yes_no(MCQ160A),
    cancer = yes_no(MCQ220),
    # Emphysema, chronic bronchitis or chronic obstructive pulmonary disease
    lung_disease = fcase(
      MCQ160G %in% 1 | MCQ160K %in% 1 | MCQ160O %in% 1, 1,
      MCQ160G %in% 2 & MCQ160K %in% 2, 0,
      default = NA_real_
    )
  )]

  hospital <- read_nhanes("HUQ", letter)[, .(SEQN, hospital_stay = yes_no(HUQ071))]

  files <- list(diabetes, pressure, smoking, conditions, hospital)
  Reduce(function(x, y) merge(x, y, by = "SEQN", all = TRUE), files)
}

# Answers on activities: 1 no difficulty, 2 some, 3 much, 4 unable
read_function_questions <- function(letter) {
  answers <- read_nhanes("PFQ", letter)
  activity <- function(letters_used) {
    as.matrix(answers[, paste0("PFQ061", letters_used), with = FALSE])
  }
  causes <- as.matrix(answers[, paste0("PFQ063", LETTERS[1:5]), with = FALSE])
  # Arthritis, back or neck problem, fracture and other injury
  musculoskeletal <- matrix(causes %in% c(10, 11, 17, 23), nrow = nrow(causes))
  named <- !is.na(causes) & causes < 77
  answers[, .(
    SEQN,
    walk_equipment = PFQ054,
    walk_quarter_mile = PFQ061B,
    climb_10_steps = PFQ061C,
    adl_limitation = any_difficulty(activity(c("H", "J", "K", "L"))),
    iadl_limitation = any_difficulty(activity(c("A", "F", "G"))),
    musculoskeletal_causes_only = rowSums(named) > 0 & rowSums(named & !musculoskeletal) == 0
  )]
}

# Sum of the 9 items of the Patient Health Questionnaire, asked from 2005 onward
read_depressive_symptoms <- function(letter) {
  answers <- read_nhanes("DPQ", letter)
  items <- as.matrix(answers[, paste0("DPQ0", 1:9, "0"), with = FALSE])
  items[items > 3] <- NA
  answers[, .(SEQN, phq9 = rowSums(items))]
}

# Fixed-width public-use linked mortality file
read_mortality <- function(first_year) {
  file <- sprintf("data/raw/NHANES_%d_%d_MORT_2019_PUBLIC.dat", first_year, first_year + 1)
  lines <- readLines(file)
  field <- function(from, to) {
    suppressWarnings(as.numeric(trimws(substr(lines, from, to))))
  }
  data.table(
    SEQN = field(1, 6),
    linkage_eligible = field(15, 15),
    died = field(16, 16),
    cause_code = field(17, 19),
    followup_months = field(46, 48)
  )
}

read_cycle <- function(first_year, letter) {
  parts <- list(
    read_examination(letter),
    read_laboratory(letter, first_year),
    read_statin_use(letter),
    read_health_questions(letter),
    read_function_questions(letter),
    read_mortality(first_year)
  )
  if (first_year >= 2005) {
    parts <- c(parts, list(read_depressive_symptoms(letter)))
  }
  if (first_year %in% c(2011, 2013)) {
    grip <- read_nhanes("MGX", letter)[, .(SEQN, grip_strength = MGDCGSZ)]
    parts <- c(parts, list(grip))
  }
  people <- read_demographics(letter, first_year)
  for (part in parts) {
    people <- merge(people, part, by = "SEQN", all.x = TRUE)
  }
  people
}

cohort <- rbindlist(
  Map(read_cycle, cycles$first_year, cycles$letter),
  use.names = TRUE, fill = TRUE
)
setkey(cohort, SEQN)

cohort[, current_smoker := fcase(
  smoking == "Current", 1,
  smoking %in% c("Never", "Former"), 0,
  default = NA_real_
)]
cohort[, egfr := estimate_gfr(creatinine, age, female)]

# Mobility limitation: difficulty walking without equipment, walking a quarter mile
# or climbing 10 steps
cohort[, limitation := fcase(
  walk_equipment %in% 1 | walk_quarter_mile %in% 2:4 | climb_10_steps %in% 2:4, 1,
  walk_equipment %in% 2 & walk_quarter_mile %in% 1 & climb_10_steps %in% 1, 0,
  default = NA_real_
)]

# Degree: severe is much difficulty, inability, or difficulty walking without equipment
cohort[, degree := fcase(
  limitation == 0, "None",
  walk_equipment %in% 1 | walk_quarter_mile %in% 3:4 | climb_10_steps %in% 3:4, "Severe",
  walk_quarter_mile %in% 2 | climb_10_steps %in% 2, "Some",
  default = NA_character_
)]

# Activity that is difficult; those who need equipment were not asked about the other two
cohort[, activity := fcase(
  limitation == 0, "None",
  walk_equipment %in% 1, "Equipment",
  walk_quarter_mile %in% 2:4 & climb_10_steps %in% 2:4, "Both",
  walk_quarter_mile %in% 2:4, "Walking",
  climb_10_steps %in% 2:4, "Stairs"
)]

cohort[, limitation_musculoskeletal_only :=
  musculoskeletal_causes_only %in% TRUE & limitation %in% 1]
cohort[, musculoskeletal_causes_only := NULL]

# Terms of the base PREVENT equations, in the order and units of the published coefficients
prevent_terms <- function(data) {
  with(data, {
    decade <- (age - 55) / 10
    non_hdl <- (total_cholesterol - hdl_cholesterol) * 0.02586 - 3.5
    hdl <- (hdl_cholesterol * 0.02586 - 1.3) / 0.3
    sbp_low <- (pmin(systolic_bp, 110) - 110) / 20
    sbp_high <- (pmax(systolic_bp, 110) - 130) / 20
    bmi_low <- (pmin(bmi, 30) - 25) / 5
    bmi_high <- (pmax(bmi, 30) - 30) / 5
    egfr_low <- (pmin(egfr, 60) - 60) / -15
    egfr_high <- (pmax(egfr, 60) - 90) / -15
    cbind(
      age = decade,
      non_hdl_cholesterol = non_hdl,
      hdl_cholesterol = hdl,
      sbp_below_110 = sbp_low,
      sbp_110_or_higher = sbp_high,
      diabetes = diabetes,
      current_smoking = current_smoker,
      bmi_below_30 = bmi_low,
      bmi_30_or_higher = bmi_high,
      egfr_below_60 = egfr_low,
      egfr_60_or_higher = egfr_high,
      bp_medication = bp_medication,
      statin = statin,
      treated_sbp = bp_medication * sbp_high,
      treated_non_hdl = statin * non_hdl,
      age_by_non_hdl = decade * non_hdl,
      age_by_hdl = decade * hdl,
      age_by_sbp = decade * sbp_high,
      age_by_diabetes = decade * diabetes,
      age_by_smoking = decade * current_smoker,
      age_by_bmi = decade * bmi_high,
      age_by_egfr = decade * egfr_low,
      constant = 1
    )
  })
}

coefficients <- fread("data/prevent_base_coefficients.csv")

# 10-year risk from the equations for women and for men
prevent_risk <- function(data, outcome) {
  terms <- prevent_terms(data)
  stopifnot(identical(colnames(terms), coefficients$term))
  women <- plogis(drop(terms %*% coefficients[[paste0("female_", outcome)]]))
  men <- plogis(drop(terms %*% coefficients[[paste0("male_", outcome)]]))
  ifelse(data$female == 1, women, men)
}

cohort[, risk_total_cvd := prevent_risk(cohort, "total_cvd")]
cohort[, risk_ascvd := prevent_risk(cohort, "ascvd")]
cohort[, risk_heart_failure := prevent_risk(cohort, "heart_failure")]

# The same risk with inputs outside the PREVENT ranges set to the limit of the range
limit_to <- function(x, low, high) pmin(pmax(x, low), high)
limited <- copy(cohort)
limited[, total_cholesterol := limit_to(total_cholesterol, 130, 320)]
limited[, hdl_cholesterol := limit_to(hdl_cholesterol, 20, 100)]
limited[, systolic_bp := limit_to(systolic_bp, 90, 200)]
limited[, egfr := limit_to(egfr, 15, 140)]
limited[, bmi := limit_to(bmi, 18.5, 39.9)]
cohort[, risk_total_cvd_limited := prevent_risk(limited, "total_cvd")]

# Eligible: examined, aged 60 to 79 years, no reported cardiovascular disease
cohort[, eligible := age >= 60 & age <= 79 & no_cvd_reported & exam_weight > 0]

inputs <- c("total_cholesterol", "hdl_cholesterol", "systolic_bp", "egfr", "bmi",
            "diabetes", "current_smoker", "bp_medication", "statin")
cohort[, inputs_complete := complete.cases(cohort[, inputs, with = FALSE])]
cohort[, inputs_in_range_except_bmi :=
  total_cholesterol %between% c(130, 320) &
  hdl_cholesterol %between% c(20, 100) &
  systolic_bp %between% c(90, 200) &
  egfr %between% c(15, 140)]
cohort[, inputs_in_range := inputs_in_range_except_bmi & bmi %between% c(18.5, 39.9)]
cohort[, linked := linkage_eligible %in% 1 & !is.na(followup_months) & !is.na(height)]
cohort[, analyzed := eligible & inputs_complete & inputs_in_range & linked & !is.na(limitation)]

flags <- c("eligible", "inputs_in_range_except_bmi", "inputs_in_range", "analyzed")
for (flag in flags) {
  set(cohort, which(is.na(cohort[[flag]])), flag, FALSE)
}

saveRDS(cohort, "data/cohort.rds")
print(cohort[, .(examined = .N, eligible = sum(eligible), analyzed = sum(analyzed))])
