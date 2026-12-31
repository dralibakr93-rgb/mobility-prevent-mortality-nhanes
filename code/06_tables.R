# Tables 1 and 2 and the supplementary tables as CSV files, from the saved results
# Model 2 adds race and ethnicity, education, income, smoking history, chronic lung disease and cancer; Model 3 also adds the PHQ-9 score
suppressPackageStartupMessages({library(data.table)})
M <- fread("results/models.csv"); R <- fread("results/absolute_risk.csv"); T1 <- fread("results/table1.csv"); P <- fread("results/prevalence.csv"); cells <- fread("results/cells.csv")
fm <- function(x) format(x,big.mark=",",trim=TRUE); hr <- function(d) sprintf("%.2f (%.2f to %.2f)",d$hr,d$lo,d$hi); pf <- function(p) ifelse(p<.001,"<0.001",ifelse(p<.01,sprintf("%.3f",p),sprintf("%.2f",p)))
out <- function(d,n) fwrite(d,file.path("results/tables",paste0(n,".csv")))
# Table 1
hd <- function(x) data.table(a=x,b="",c="",d=""); rw <- function(l,lab=l) { z <- T1[match(l,label)]; data.table(a=lab,b=z$none,c=z$any,d=sub("^-0.00$","0.00",sprintf("%.2f",z$smd))) }
t1 <- rbind(data.table(a="Participants, n",b="5,050",c="1,890",d=""),rw(c("Age, years","Women"),c("Age, years, mean (SD)","Women, n (%)")),hd("Race and ethnicity, n (%)"),rw(c("Non-Hispanic White","Non-Hispanic Black","Hispanic","Other race or ethnicity")),hd("Education, n (%)"),rw(c("Less than high school","High school","More than high school")),rw("Family income to poverty ratio","Family income to poverty ratio, mean (SD)"),hd("Smoking, n (%)"),rw(c("Never smoked","Former smoker","Current smoker"),c("Never","Former","Current")),
 hd("PREVENT inputs and risk"),rw(c("Systolic blood pressure, mm Hg","Total cholesterol, mg/dL","HDL cholesterol, mg/dL","Body mass index, kg/m2","eGFR, mL/min/1.73 m2"),c("Systolic blood pressure, mm Hg, mean (SD)","Total cholesterol, mg/dL, mean (SD)","HDL cholesterol, mg/dL, mean (SD)","Body mass index, kg/m\u00b2, mean (SD)","eGFR, mL/min/1.73 m\u00b2, mean (SD)")),rw(c("Diabetes","Antihypertensive medication","Statin"),c("Diabetes, n (%)","Antihypertensive medication, n (%)","Statin, n (%)")),rw(c("PREVENT 10-year total CVD risk, %","PREVENT 10-year ASCVD risk, %"),c("10-year total CVD risk, %, mean (SD)","10-year ASCVD risk, %, mean (SD)")),
 hd("Health and function, n (%)"),rw(c("Arthritis","Chronic lung disease","Cancer history","PHQ-9 score of 10 or higher","Hospital stay in past year","Limitation in activities of daily living","Limitation in instrumental activities"),c("Arthritis","Chronic lung disease","History of cancer","PHQ-9 score of 10 or higher","Hospital stay in the past year","Limitation in activities of daily living","Limitation in instrumental activities")))
names(t1) <- c("Characteristic","No mobility limitation","Mobility limitation","SMD")
out(t1,"Table 1")
# Table 2
A <- readRDS("results/setup.rds")$D[ok==TRUE]; g <- function(an,tm) lapply(c("cvd","ncv","dth"),function(o) M[analysis==an&term==tm&outcome==o])
ln <- function(lab,sel,an,tm,ref=FALSE) { n <- sum(sel); e <- c(sum(A$cvd[sel]),sum(A$ncv[sel])); v <- if(ref) c("1 (reference)","1 (reference)") else { z <- g(an,tm); c(hr(z[[1]]),hr(z[[2]])) }; data.table(a=lab,b=fm(n),c=as.character(e[1]),d=if(e[1]<10) paste0(v[1],"\u2020") else v[1],e=as.character(e[2]),f=v[2]) } # \u2020 marks an estimate based on 5 to 9 deaths
sp <- function(x) data.table(a=x,b="",c="",d="",e="",f=""); ty <- A$item
t2 <- rbind(sp("Mobility limitation"),ln("None",A$mob==0,ref=TRUE),ln("Any (primary analysis)",A$mob==1,"Primary model","mob"),sp("Degree of difficulty"),ln("Some",A$levn==1,"Degree","levSome"),ln("Severe",A$levn==2,"Degree","levMuch"),
 data.table(a="Per degree",b="",c="",d=hr(M[analysis=="Degree trend"&outcome=="cvd"]),e="",f=hr(M[analysis=="Degree trend"&outcome=="ncv"])),sp("Activity"),ln("Stairs only",ty=="Stairs","Item","itemStairs"),ln("Walking a quarter mile only",ty=="Walk","Item","itemWalk"),ln("Both",ty=="Both","Item","itemBoth"),ln("Walking without equipment",ty=="Equip","Item","itemEquip"),
 sp("Any limitation, further adjustment"),{ z <- M[analysis=="Model 2"]; data.table(a="Model 2",b=fm(z$n[1]),c=as.character(z[outcome=="cvd"]$events),d=hr(z[outcome=="cvd"]),e=as.character(z[outcome=="ncv"]$events),f=hr(z[outcome=="ncv"])) },{ z <- M[analysis=="Model 2, Model 3 participants"]; data.table(a="Model 2 in Model 3 sample",b=fm(z$n[1]),c=as.character(z[outcome=="cvd"]$events),d=hr(z[outcome=="cvd"]),e=as.character(z[outcome=="ncv"]$events),f=hr(z[outcome=="ncv"])) },{ z <- M[analysis=="Model 3"]; data.table(a="Model 3",b=fm(z$n[1]),c=as.character(z[outcome=="cvd"]$events),d=hr(z[outcome=="cvd"]),e=as.character(z[outcome=="ncv"]$events),f=hr(z[outcome=="ncv"])) })
names(t2) <- c("Group","n","CV deaths","CV death, HR (95% CI)","Non-CV deaths","Non-CV death, HR (95% CI)")
out(t2,"Table 2")
# Supplementary Table S1, eligible adults analyzed and not analyzed (unweighted)
D <- readRDS("results/setup.rds")$D; E <- D[inc==TRUE]; E[, ex:=ok!=TRUE | is.na(ok)]
np <- function(v) { z <- v[!is.na(v)]; sprintf("%s (%.1f)",fm(sum(z)),100*mean(z)) }; ms <- function(v) sprintf("%.1f (%.1f)",mean(v,na.rm=TRUE),sd(v,na.rm=TRUE))
sm <- function(v,b) { x <- v[!b&!is.na(v)]; y <- v[b&!is.na(v)]; sprintf("%.2f",(mean(y)-mean(x))/sqrt((var(x)+var(y))/2)) }
r1 <- function(l,v,f) data.table(a=l,b=f(v[!E$ex]),c=f(v[E$ex]),d=sm(as.numeric(v),E$ex))
s1 <- rbind(data.table(a="Participants, n",b=fm(sum(!E$ex)),c=fm(sum(E$ex)),d=""),r1("Age, years, mean (SD)",E$age,ms),r1("Women, n (%)",E$female==1,np),r1("Non-Hispanic Black, n (%)",E$race4=="Black",np),r1("Hispanic, n (%)",E$race4=="Hispanic",np),r1("Less than high school education, n (%)",E$edu3=="<HS",np),r1("Family income to poverty ratio, mean (SD)",E$pir,ms),r1("Diabetes, n (%)",E$dm==1,np),r1("Current smoking, n (%)",E$smk==1,np),r1("Mobility limitation, n (%)",E$mob==1,np),r1("Died during follow-up, n (%)",E$death==1,np))
names(s1) <- c("Characteristic","Analyzed","Not analyzed","SMD")
out(s1,"Supplementary Table S1")
# Supplementary Table S2, confidence intervals for the 10-year risks of Figure 3, and standardized risks by degree of difficulty
pc <- function(m) { z <- R[measure==m]; sprintf("%.1f (%.1f to %.1f)",100*z$est,100*z$lo,100*z$hi) }
mk <- function(m,d) if(d<5) "NR" else if(d<10) paste0(pc(m),"\u2020") else pc(m)
bn <- c("<7.5%","7.5% to <15%",">=15%","All"); lv <- c("None","Some","Much","Any"); ll <- c("No limitation","Some difficulty","Severe difficulty","Any limitation"); hd2 <- function(x) data.table(a=x,b="",c="")
s2 <- rbindlist(lapply(1:4,function(i) rbind(hd2(c("PREVENT risk below 7.5%","PREVENT risk 7.5% to below 15%","PREVENT risk 15% or higher","All participants")[i]),rbindlist(lapply(1:4,function(j) { z <- cells[b==bn[i]&l==lv[j]]; k <- paste(bn[i],lv[j],sep=" | "); data.table(a=ll[j],b=mk(paste(k,"| CVD"),z$cvd10),c=mk(paste(k,"| Non-CVD"),z$ncv10)) })))))
s2 <- rbind(s2,hd2("Standardized for PREVENT risk, age and sex"),data.table(a=c("Some difficulty","Severe difficulty"),b=sapply(c("CVD Some","CVD Severe"),pc),c=sapply(c("Non-CVD Some","Non-CVD Severe"),pc)))
names(s2) <- c("Group","Cardiovascular death, % (95% CI)","Noncardiovascular death, % (95% CI)")
out(s2,"Supplementary Table S2")
# Supplementary Table S3, prevalence
gp <- c("All","Men","Women","60 to 69","70 to 79","2015 to 2018","Total CVD <7.5%","Total CVD 7.5% to <15%","Total CVD >=15%","ASCVD <3%","ASCVD 3% to <5%","ASCVD 5% to <10%","ASCVD >=10%"); gl <- c("All","Men","Women","Age 60 to 69 years","Age 70 to 79 years","Cycles 2015 to 2018","Below 7.5%","7.5% to below 15%","15% or higher","Below 3%","3% to below 5%","5% to below 10%","10% or higher")
pv <- function(g,m) { z <- P[group==g&measure==m]; c(sprintf("%.1f (%.1f to %.1f)",z$pct,z$lo,z$hi),sprintf("%.1f",z$adults_m)) }
s3 <- rbindlist(lapply(seq_along(gp),function(i) { x <- pv(gp[i],"mob==1"); y <- pv(gp[i],"levn==2"); n <- P[group==paste(gp[i],"no statin")&measure=="mob==1"]; data.table(a=gl[i],b=x[1],c=x[2],d=if(nrow(n)) sprintf("%.1f",n$adults_m) else "",e=y[1],f=y[2]) }))
s3 <- rbind(s3[1:6],sp("PREVENT 10-year total cardiovascular risk"),s3[7:9],sp("PREVENT 10-year ASCVD risk"),s3[10:13]); names(s3) <- c("Group","Any limitation, % (95% CI)","US adults with any limitation, millions","Of these, not taking a statin, millions","Severe difficulty, % (95% CI)","US adults with severe difficulty, millions")
out(s3,"Supplementary Table S3")
