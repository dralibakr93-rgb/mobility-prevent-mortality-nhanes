# Missing values by variable and survey cycle, with the totals of results/missing.csv
suppressPackageStartupMessages(library(data.table))
D <- readRDS("data/cohort.rds")
E <- D[inc==TRUE]; A <- D[ok==TRUE]
E[, any_input := fifelse(cc, 1, NA_real_)]
A[, edu3 := fcase(edu%in%1:2,1,edu==3,2,edu%in%4:5,3,default=NA_real_)]
cyc <- function(y) sprintf("%d-%d", y, y+1)
one <- function(d, v, lab, set) { a <- d[, .(miss=sum(is.na(get(v))), N=.N), by=.(cycle=cyc(y))]; rbind(a, d[, .(cycle="All", miss=sum(is.na(get(v))), N=.N)])[, `:=`(var=lab, set=set)][] }
e <- c(any_input="At least 1 PREVENT input", egfr="eGFR", tc="Total cholesterol", hdl="HDL cholesterol", sbp="Systolic blood pressure", bmi="Body mass index", bptx="Antihypertensive use", smk="Current smoking", dm="Diabetes", statin="Statin use", mob="Mobility")
a <- c(pir="Family income", phq="Depressive symptoms", copdx="Chronic lung disease", arth="Arthritis", ca="Cancer history", edu3="Education", smkh="Smoking history")
M <- rbind(rbindlist(lapply(names(e), function(v) one(E, v, e[[v]], "Eligible adults"))), rbindlist(lapply(names(a), function(v) if (v=="phq") one(A[y>2003], v, a[[v]], "Analysed cohort") else one(A, v, a[[v]], "Analysed cohort"))))
M <- rbind(M, data.table(cycle="2003-2004", miss=NA, N=NA, var="Depressive symptoms", set="Analysed cohort"))
# totals must equal the saved ones
s <- fread("results/missing.csv"); k <- merge(M[cycle=="All"], s, by="var"); stopifnot(nrow(k)==nrow(s), all(k$miss.x==k$miss.y), all(k$N.x==k$N.y))
fwrite(M, "results/missing_by_cycle.csv"); print(dcast(M[, p:=round(100*miss/N,1)], var~cycle, value.var="p"))
