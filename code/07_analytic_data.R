# Analytic dataset (one row per analyzed participant) and its data dictionary
suppressPackageStartupMessages(library(data.table))
D <- readRDS("results/setup.rds")$D[ok==TRUE]
v <- fread(text='variable|label|values
SEQN|Respondent sequence number|NHANES identifier
y|First year of the survey cycle|2003 to 2017
strat|Masked variance stratum|SDMVSTRA
psu|Masked variance sampling unit|SDMVPSU
wt|Examination weight divided by 8 cycles|number of US adults represented
age|Age at screening|years
female|Sex|1 woman, 0 man
race4|Race and ethnicity|White, Black, Hispanic, Other
edu3|Education|<HS, HS, >HS
pir|Family income to poverty ratio|0 to 5
smkh|Smoking history|Never, Former, Current
smk|Current smoking|1 yes, 0 no
sbp|Systolic blood pressure, mean after dropping the first reading|mm Hg
tc|Total cholesterol|mg/dL
hdl|HDL cholesterol|mg/dL
bmi|Body mass index|kg/m2
ht|Standing height|cm
scr|Serum creatinine, 2005 to 2006 recalibrated|mg/dL
egfr|Estimated glomerular filtration rate, 2021 creatinine equation|mL/min/1.73 m2
dm|Diabetes|1 yes, 0 no
bptx|Blood pressure medication|1 yes, 0 no
statin1|Statin in the prescription record|1 yes, 0 no
total_cvd|PREVENT 10-year risk of total cardiovascular disease|probability
ascvd|PREVENT 10-year risk of atherosclerotic cardiovascular disease|probability
heart_failure|PREVENT 10-year risk of heart failure|probability
mob|Any mobility limitation|1 yes, 0 no
lev|Degree of mobility limitation|None, Some, Much (much difficulty, inability or difficulty walking without equipment)
item|Activity that is difficult|None, Stairs, Walk, Both, Equip
eq|Difficulty walking without special equipment (PFQ054)|1 yes, 2 no
wk|Difficulty walking a quarter mile (PFQ061B)|1 none, 2 some, 3 much, 4 unable
st|Difficulty climbing 10 steps (PFQ061C)|1 none, 2 some, 3 much, 4 unable
mskonly|Difficulty attributed only to musculoskeletal causes|1 yes, 0 no
adl|Limitation in activities of daily living|1 yes, 0 no
iadl|Limitation in instrumental activities|1 yes, 0 no
arth|Arthritis|1 yes, 0 no
copdx|Chronic lung disease|1 yes, 0 no
ca|History of cancer|1 yes, 0 no
hosp|Hospital stay in the past year|1 yes, 2 no
phq|PHQ-9 score, from 2005 onward|0 to 27
grip|Combined grip strength, 2011 to 2014|kg
t|Follow-up from the examination|years
dth|Death from any cause|1 yes, 0 no
cvd|Cardiovascular death (heart disease or cerebrovascular disease)|1 yes, 0 no
ncv|Noncardiovascular death|1 yes, 0 no
cause|Leading underlying cause of death (UCOD_LEADING)|public-use linked mortality file codes', sep="|")
fwrite(D[, v$variable, with=FALSE], "data/analytic_data.csv"); fwrite(v, "data/data_dictionary.csv")
cat(nrow(D), "participants,", nrow(v), "variables\n")
