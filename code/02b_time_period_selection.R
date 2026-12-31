# Checks of the main association: proportional hazards, follow-up horizon, survey cycle, overlap of the groups, selection of the cohort and definition of the causes
suppressPackageStartupMessages({library(data.table);library(survey);library(survival);library(splines)}); options(survey.lonely.psu="adjust")
s <- readRDS("results/setup.rds"); D <- s$D; A <- D[ok==TRUE]
dsg <- function(d, w=~wt) svydesign(~psu, strata=~interaction(y,strat,drop=TRUE), weights=w, data=d, nest=TRUE)
adj <- "L1+L2+L3+G1+G2+G3+female"; oc <- c("cvd","ncv","dth")
row <- function(m, term, lab, d, o) { b <- coef(m)[term]; e <- sqrt(diag(vcov(m)))[term]; dd <- degf(d); q <- qt(.975,dd); data.table(analysis=lab,outcome=o,term=term,n=m$n,events=m$nevent,hr=exp(b),lo=exp(b-q*e),hi=exp(b+q*e),p=2*pt(-abs(b/e),dd),b=b,se=e) }
fit <- function(o, d, a=adj, x="mob", s="t") svycoxph(as.formula(paste0("Surv(",s,",",o,")~",x,"+",a)), design=d)
R <- list(); add <- function(...) R[[length(R)+1]] <<- row(...)
des <- dsg(D); co <- subset(des, ok%in%TRUE)

# 1. Follow-up horizon: events after 5 or 10 years are censored
for (h in c(5,10)) for (o in oc) { Z <- copy(D); Z[, tc_ := pmin(t,h)][, ev_ := as.integer(get(o)==1 & t<=h)]; d <- subset(dsg(Z), ok%in%TRUE); m <- fit("ev_",d,s="tc_"); add(m,"mob",sprintf("First %d years of follow-up only",h),d,o) }
# cycles in which every participant could be followed for 10 years
for (o in oc) { Z <- copy(D); Z[, tc_ := pmin(t,10)][, ev_ := as.integer(get(o)==1 & t<=10)]; d <- subset(dsg(Z), ok%in%TRUE & y<=2007); m <- fit("ev_",d,s="tc_"); add(m,"mob","Cycles 2003 to 2008, 10 years",d,o) }

# 2. Survey cycle: adjusted for, stratified by, early against late, each cycle left out
for (o in oc) { m <- fit(o,co,paste0(adj,"+factor(y)")); add(m,"mob","Survey cycle added",co,o); m <- fit(o,co,paste0(adj,"+strata(y)")); add(m,"mob","Separate baseline hazard for each cycle",co,o) }
Z <- copy(D); Z[, late := as.integer(y>=2011)][, cyn := (y-2003)/2]; dz <- subset(dsg(Z), ok%in%TRUE)
for (o in oc) { m <- fit(o,dz,paste0(adj,"+late"),"mob*late"); add(m,"mob:late","Interaction: cycles 2011 to 2018",dz,o); m <- fit(o,dz,paste0(adj,"+cyn"),"mob*cyn"); add(m,"mob:cyn","Interaction: per cycle",dz,o)
  for (k in 0:1) { d <- subset(dz, late==k); m <- fit(o,d); add(m,"mob",c("Cycles 2003 to 2010","Cycles 2011 to 2018")[k+1],d,o) }
  for (yy in sort(unique(A$y))) { d <- subset(dz, y!=yy); m <- fit(o,d); add(m,"mob",sprintf("%d to %d left out",yy,yy+1),d,o) } }

# 3. Cohort selection: adults excluded only because body mass index was outside the range, which the total cardiovascular equation does not use
Z <- copy(D); Z[, r4 := tc>=130&tc<=320&hdl>=20&hdl<=100&sbp>=90&sbp<=200&egfr>=15&egfr<=140]; Z[, okb := inc&cc&r4%in%TRUE&elig%in%1&!is.na(mo)&!is.na(mob)&!is.na(ht)]; Z[, okb := okb%in%TRUE]
d <- subset(dsg(Z), okb); for (o in oc) add(fit(o,d),"mob","Any body mass index",d,o)
# inverse probability of being analyzed, among eligible adults with known mobility and follow-up
Z[, el := (inc & elig%in%1 & !is.na(mo) & !is.na(mob))%in%TRUE][, inn := as.integer(ok%in%TRUE)]
Z[, `:=`(e_ = fifelse(is.na(edu3),"Unknown",as.character(edu3)), s_ = fifelse(is.na(smkh),"Unknown",as.character(smkh)), h_ = fifelse(hosp%in%1,"Yes",fifelse(hosp%in%2,"No","Unknown")), a_ = fifelse(arth%in%1,"Yes",fifelse(arth%in%0,"No","Unknown")), c_ = fifelse(ca%in%1,"Yes",fifelse(ca%in%0,"No","Unknown")), l_ = fifelse(copdx%in%1,"Yes",fifelse(copdx%in%0,"No","Unknown")), i_ = fifelse(is.na(pir),"Unknown",fifelse(pir<1.3,"Low",fifelse(pir<3.5,"Middle","High"))), dm_ = fifelse(is.na(dm),"Unknown",fifelse(dm==1,"Yes","No")), end = fcase(cvd==1,"CV",ncv==1,"Other",default="Alive"))]
E <- Z[el==TRUE]; pm <- glm(inn ~ factor(lev, levels=c("None","Some","Much"))*end + G1+G2+G3 + female + race4 + e_ + i_ + s_ + h_ + a_ + c_ + l_ + dm_ + factor(y) + log(t), data=E, family=binomial)
E[, pin := fitted(pm)]; Z[E, on="SEQN", pin := i.pin]; Z[, wip := fifelse(inn==1&!is.na(pin), wt/pin, wt)]
cat("analyzed", sum(E$inn), "of", nrow(E), " P(analyzed):", round(quantile(E[inn==1]$pin,c(0,.01,.5,.99,1)),2), "\n")
d <- subset(dsg(Z,~wip), ok%in%TRUE); for (o in oc) add(fit(o,d),"mob","Weighted for the chance of being analyzed",d,o)

# 4. Wider cardiovascular definition: deaths from diabetes and kidney disease counted as cardiovascular
Z <- copy(D); Z[, cw := as.integer(dth==1 & cause%in%c(1,5,7,9))][, nw := as.integer(dth==1 & cw==0)]; d <- subset(dsg(Z), ok%in%TRUE)
add(fit("cw",d),"mob","Diabetes and kidney deaths counted as cardiovascular",d,"cvd"); add(fit("nw",d),"mob","Diabetes and kidney deaths counted as cardiovascular",d,"ncv")

# 5. Overlap: for each participant with limitation, participants without it of the same sex, within 2 years of age and 2 percentage points of PREVENT risk
A[, r := 100*total_cvd]; n0 <- function(i) sum(A$mob==0 & A$sex==A$sex[i] & abs(A$age-A$age[i])<=2 & abs(A$r-A$r[i])<=2)
A[, nc := vapply(seq_len(.N), n0, 0L)]; O <- A[mob==1, .(participants=.N, median=as.numeric(median(nc)), p5=as.numeric(quantile(nc,.05)), under10=sum(nc<10), none=sum(nc==0)), by=.(band=cut(r,c(0,7.5,15,100),right=FALSE,labels=c("<7.5%","7.5% to <15%",">=15%")))][order(band)]
O <- rbind(O, A[mob==1, .(band="All", participants=.N, median=as.numeric(median(nc)), p5=as.numeric(quantile(nc,.05)), under10=sum(nc<10), none=sum(nc==0))]); fwrite(O,"results/overlap.csv"); print(O)
rg <- A[, .(min=min(r),p1=quantile(r,.01),p50=median(r),p99=quantile(r,.99),max=max(r)), by=mob]; print(rg)
A[, n1 := vapply(seq_len(.N), function(i) sum(A$mob==1 & A$sex==A$sex[i] & abs(A$age-A$age[i])<=2 & abs(A$r-A$r[i])<=2), 0L)][, cs := fifelse(mob==1, nc>=10, n1>=10)]
Z <- copy(D); Z[A, on="SEQN", cs := i.cs]; d <- subset(dsg(Z), ok%in%TRUE & cs%in%TRUE); cat("common support n", sum(A$cs), "\n"); for (o in oc) add(fit(o,d),"mob","At least 10 comparable participants in the other group",d,o)
R <- rbindlist(R); fwrite(R,"results/further_checks.csv")
print(R[outcome!="dth",.(analysis,outcome,term,n,events,est=sprintf("%.2f (%.2f-%.2f)",hr,lo,hi),p=signif(p,2))],nrows=200)

# 6. Proportional hazards: follow-up split by year, each term by time since the examination, survey design kept
V <- c("t","cvd","ncv","dth","mob","L1","L2","L3","G1","G2","G3","female","ok","y","strat","psu","wt","SEQN","lpc","age")
PH <- list(); for (o in oc) { x <- as.data.table(survSplit(as.formula(paste0("Surv(t,",o,")~.")), data=as.data.frame(D[,V,with=FALSE]), cut=1:16, episode="k", start="t0")); x[, tm := (pmin(k,17)-.5-5)/5][, `:=`(m_t=mob*tm, p_t=lpc*tm, a_t=(age-70)/10*tm, f_t=female*tm)]
  d <- subset(dsg(x), ok%in%TRUE); f <- function(z) svycoxph(as.formula(paste0("Surv(t0,t,",o,")~mob+",adj,"+",z)), design=d)
  m <- f("m_t"); PH[[length(PH)+1]] <- row(m,"m_t","Mobility limitation by time, per 5 years",d,o)
  m2 <- f("p_t+a_t+f_t"); for (z in c("p_t","a_t","f_t")) PH[[length(PH)+1]] <- row(m2,z,c(p_t="PREVENT risk by time, per logit and 5 years",a_t="Age by time, per 10 years and 5 years",f_t="Sex by time, per 5 years")[[z]],d,o)
  PH[[length(PH)+1]] <- row(m2,"mob","Mobility limitation, other terms allowed to vary with time",d,o) }
PH <- rbindlist(PH); fwrite(PH,"results/proportional_hazards.csv"); print(PH[,.(analysis,outcome,est=sprintf("%.2f (%.2f-%.2f)",hr,lo,hi),p=signif(p,2))])
