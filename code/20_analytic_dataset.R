# Analytic dataset, one row for each analyzed participant, and its data dictionary
# Reads data/model_data.rds
# Writes data/analytic_data.csv and data/data_dictionary.csv

library(data.table)

cohort <- readRDS("data/model_data.rds")[analyzed == TRUE]

describe <- function(variable, label, values) data.table(variable, label, values)
yes_no <- "1 yes, 0 no"
difficulty <- "1 none, 2 some, 3 much, 4 unable"

dictionary <- rbind(
  describe("SEQN", "Respondent sequence number", "NHANES identifier"),
  describe("cycle", "First year of the survey cycle", "2003 to 2017"),
  describe("stratum", "Masked variance stratum", "SDMVSTRA"),
  describe("psu", "Masked variance sampling unit", "SDMVPSU"),
  describe("exam_weight", "Examination weight divided by 8 cycles", "US adults represented"),
  describe("age", "Age at screening", "years"),
  describe("female", "Sex", "1 woman, 0 man"),
  describe("race_ethnicity", "Race and ethnicity", "White, Black, Hispanic, Other"),
  describe("education", "Education", "Below high school, High school, Beyond high school"),
  describe("income_ratio", "Family income to poverty ratio", "0 to 5"),
  describe("smoking", "Smoking history", "Never, Former, Current"),
  describe("systolic_bp", "Systolic blood pressure, first reading dropped", "mm Hg"),
  describe("total_cholesterol", "Total cholesterol", "mg/dL"),
  describe("hdl_cholesterol", "HDL cholesterol", "mg/dL"),
  describe("bmi", "Body mass index", "kg/m2"),
  describe("height", "Standing height", "cm"),
  describe("creatinine", "Serum creatinine, 2005 to 2006 recalibrated", "mg/dL"),
  describe("egfr", "Estimated GFR, 2021 creatinine equation", "mL/min/1.73 m2"),
  describe("diabetes", "Diabetes", yes_no),
  describe("bp_medication", "Blood pressure medication", yes_no),
  describe("statin", "Statin in the prescription record", yes_no),
  describe("risk_total_cvd", "PREVENT 10-year risk of total CVD", "probability"),
  describe("risk_ascvd", "PREVENT 10-year risk of ASCVD", "probability"),
  describe("risk_heart_failure", "PREVENT 10-year risk of heart failure", "probability"),
  describe("limitation", "Any mobility limitation", yes_no),
  describe("degree", "Degree of mobility limitation", "None, Some, Severe"),
  describe("activity", "Activity that is difficult", "None, Stairs, Walking, Both, Equipment"),
  describe("walk_equipment", "Difficulty walking without equipment (PFQ054)", "1 yes, 2 no"),
  describe("walk_quarter_mile", "Walking a quarter mile (PFQ061B)", difficulty),
  describe("climb_10_steps", "Climbing 10 steps (PFQ061C)", difficulty),
  describe("limitation_musculoskeletal_only", "Musculoskeletal causes only", "TRUE, FALSE"),
  describe("adl_limitation", "Limitation in activities of daily living", yes_no),
  describe("iadl_limitation", "Limitation in instrumental activities", yes_no),
  describe("arthritis", "Arthritis", yes_no),
  describe("lung_disease", "Chronic lung disease", yes_no),
  describe("cancer", "History of cancer", yes_no),
  describe("hospital_stay", "Hospital stay in the past year", yes_no),
  describe("phq9", "PHQ-9 score, from 2005 onward", "0 to 27"),
  describe("grip_strength", "Combined grip strength, 2011 to 2014", "kg"),
  describe("followup_years", "Follow-up from the examination", "years"),
  describe("any_death", "Death from any cause", yes_no),
  describe("cardiovascular_death", "Death from heart or cerebrovascular disease", yes_no),
  describe("noncardiovascular_death", "Death from another cause", yes_no),
  describe("cause_code", "Underlying cause of death (UCOD_LEADING)", "codes of the mortality file")
)

fwrite(cohort[, dictionary$variable, with = FALSE], "data/analytic_data.csv")
fwrite(dictionary, "data/data_dictionary.csv")
print(c(participants = nrow(cohort), variables = nrow(dictionary)))
