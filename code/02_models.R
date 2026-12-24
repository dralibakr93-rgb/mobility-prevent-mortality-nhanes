# Cause-specific Cox models, design-based
suppressPackageStartupMessages({library(data.table);library(survey);library(survival);library(splines)})
options(survey.lonely.psu="adjust")
D <- readRDS("data/cohort.rds")
D <- D[!is.na(w) & w > 0]
D[, wt := w*10/8]                                  # examination weight over 8 cycles
D[, `:=`(t = pmax(mo, .5)/12, cvd = as.integer(death==1 & cause %in% c(1,5)), dth = as.integer(death==1))]
D[, ncv := as.integer(dth==1 & cvd==0)]
D[is.na(t), t := 1]; for (v in c("cvd","ncv","dth")) set(D, which(is.na(D[[v]])), v, 0L)
D[, lp := qlogis(total_cvd)][, lpa := qlogis(ascvd)][, lph := qlogis(heart_failure)]
D[, female := as.integer(sex==2)]
D[, lev := factor(lev, c("None","Some","Much"))][, item := factor(item, c("None","Stairs","Walk","Both","Equip"))]
D[, levn := as.integer(lev)-1L]
D[, walkq := fcase(item=="None"|item=="Stairs",0,item%in%c("Walk","Both","Equip"),1)]
D[, race4 := factor(fcase(race==3,"White",race==4,"Black",race%in%1:2,"Hispanic",default="Other"),c("White","Black","Hispanic","Other"))]
D[, edu3 := factor(fcase(edu%in%1:2,"<HS",edu==3,"HS",edu%in%4:5,">HS",default=NA),c(">HS","HS","<HS"))]
D[, smkh := factor(smkh, c("Never","Former","Current"))]
D[, age70 := as.integer(age>=70)]
# spline bases: knots fixed at cohort tertiles, boundaries at the cohort range
A <- D[ok==TRUE]; kp <- quantile(A$lp, c(1/3,2/3)); bp <- range(A$lp); ka <- quantile(A$age, c(1/3,2/3)); ba <- c(60,79)
bas <- function(x, k, b, nm) { z <- which(is.finite(x)); m <- matrix(NA_real_, length(x), 3); m[z,] <- ns(x[z], knots=k, Boundary.knots=b); for (j in 1:3) set(D, NULL, paste0(nm,j), m[,j]) }
bas(D$lp,kp,bp,"L"); bas(D$age,ka,ba,"G"); bas(D$lpw,kp,bp,"W")
for (z in c("lpa","lph")) bas(D[[z]], quantile(A[[z]],c(1/3,2/3)), range(A[[z]]), toupper(z))
D[, lpc := lp-weighted.mean(A$lp,A$wt)]
hs <- as.matrix(D[,.(h1,h2,h3,h4,h5)]); inm <- matrix(hs %in% c(10,11,17,23),nrow(hs)); any1 <- rowSums(!is.na(hs)&hs<77)>0
D[, mskonly := as.integer(any1 & rowSums(!is.na(hs) & hs<77 & !inm)==0 & mob%in%1)]
D[, two := 2][, age2 := age+t]
des <- svydesign(~psu, strata=~interaction(y,strat,drop=TRUE), weights=~wt, data=D, nest=TRUE)
co <- subset(des, ok %in% TRUE); df <- degf(co); q <- qt(.975, df)
cat("design df", df, " n", sum(D$ok,na.rm=TRUE), "\n")
ag <- "G1+G2+G3"; base <- paste0("L1+L2+L3+",ag,"+female")
fit <- function(y, x, adj=base, d=co, start=NULL) svycoxph(as.formula(paste0("Surv(", if(!is.null(start)) paste0(start,","), "t,", y, ")~", x, "+", adj)), design=d)
row <- function(m, term, lab, d=co, ev) { b <- coef(m)[term]; s <- sqrt(diag(vcov(m)))[term]; dd <- degf(d); qq <- qt(.975,dd)
  data.table(analysis=lab, outcome=ev, term=term, n=m$n, events=m$nevent, hr=exp(b), lo=exp(b-qq*s), hi=exp(b+qq*s), p=2*pt(-abs(b/s),dd), b=b, se=s) }
R <- list(); add <- function(x) R[[length(R)+1]] <<- x
oc <- c("cvd","ncv","dth")
for (o in oc) { m <- fit(o,"mob"); add(row(m,"mob","Primary model",ev=o))
  m <- fit(o,"mob",paste0("female+",ag)); add(row(m,"mob","Age and sex only",ev=o))
  m <- fit(o,"lev"); for (k in c("levSome","levMuch")) add(row(m,k,"Degree",ev=o)); m <- fit(o,"levn"); add(row(m,"levn","Degree trend",ev=o))
  m <- fit(o,"item"); for (k in paste0("item",c("Stairs","Walk","Both","Equip"))) add(row(m,k,"Item",ev=o))
  m <- fit(o,"walkq"); add(row(m,"walkq","Any walking difficulty",ev=o)) }
# models 2 and 3, each with the primary model in the same participants
adj2 <- paste0(base,"+race4+edu3+pir+smkh+copdx+ca")
c2 <- subset(co, !is.na(pir)&!is.na(edu3)&!is.na(copdx)&!is.na(ca)&!is.na(smkh)); c3 <- subset(c2, !is.na(phq))
for (o in oc) { add(row(fit(o,"mob",base,c2),"mob","Primary model, Model 2 participants",c2,o)); add(row(fit(o,"mob",adj2,c2),"mob","Model 2",c2,o))
  add(row(fit(o,"mob",base,c3),"mob","Primary model, Model 3 participants",c3,o)); add(row(fit(o,"mob",paste0(adj2,"+phq"),c3),"mob","Model 3",c3,o)) }
# interactions
int <- function(o,v,lab) { m <- fit(o,paste0(if (v=="lpc") "mob+mob:" else "mob*",v), if (v=="female") sub("\\+female","",base) else base); k <- grep(":",names(coef(m)),value=TRUE); add(row(m,k,paste("Interaction:",lab),ev=o)) }
for (o in c("cvd","ncv")) { int(o,"female","sex"); int(o,"age70","age 70 to 79"); int(o,"lpc","PREVENT, per logit") }
for (o in oc) for (s in list(c("female==0","Men"),c("female==1","Women"),c("age70==0","Age 60 to 69"),c("age70==1","Age 70 to 79"))) {
  d <- eval(parse(text=paste0("subset(co,",s[1],")"))); a <- if (grepl("female",s[1])) sub("\\+female","",base) else sub(ag,"age",base,fixed=TRUE); add(row(fit(o,"mob",a,d),"mob",s[2],d,o)) }
# sensitivity
S <- list("First 2 years of follow-up excluded"="t>2","Arthritis excluded"="arth%in%0","Limitation from musculoskeletal conditions only excluded"="mskonly==0","Cancer history excluded"="ca%in%0",
 "Chronic lung disease excluded"="copdx%in%0","Statin users excluded"="statin==0","Hospital stay in past year excluded"="hosp%in%2","Never smokers"="smkh%in%'Never'","2011 to 2014 excluded"="!(y%in%c(2011,2013))")
for (o in oc) for (i in names(S)) { d <- eval(parse(text=paste0("subset(co,",S[[i]],")"))); m <- if (i==names(S)[1]) svycoxph(as.formula(paste0("Surv(two,t,",o,")~mob+",base)),design=d) else fit(o,"mob",base,d); add(row(m,"mob",i,d,o)) }
for (z in list(c("LPA","PREVENT ASCVD as anchor"),c("LPH","PREVENT heart failure as anchor")))
  for (o in oc) add(row(fit(o,"mob",paste0(paste0(z[1],1:3,collapse="+"),"+",ag,"+female")),"mob",z[2],ev=o))
# inputs outside the ranges set to the limit
co_ <- subset(des, inc&cc&elig%in%1&!is.na(mo)&!is.na(mob)&!is.na(ht)); for (o in oc) add(row(fit(o,"mob",gsub("L([123])","W\\1",base),co_),"mob","Inputs outside PREVENT ranges set to the limit",co_,o))
# age as the time scale
for (o in oc) { m <- svycoxph(as.formula(paste0("Surv(age,age2,",o,")~mob+L1+L2+L3+female")),design=co); add(row(m,"mob","Age as the time scale",ev=o)) }
R <- rbindlist(R)
# time bands: before and after 5 years
sp <- as.data.table(survSplit(Surv(t,ev)~., data=transform(as.data.frame(D[,.(t,ev=cvd,ev2=cause,mob,L1,L2,L3,G1,G2,G3,female,ok,y,strat,psu,wt,SEQN)])), cut=5, episode="band"))
sp[, late := band-1]; ds <- subset(svydesign(~psu,strata=~interaction(y,strat,drop=TRUE),weights=~wt,data=sp,nest=TRUE), ok%in%TRUE)
m <- svycoxph(as.formula(paste0("Surv(tstart,t,ev)~mob+mob:late+",base)),design=ds); R <- rbind(R,row(m,"mob","First 5 years",ds,"cvd"),row(m,"mob:late","Change after 5 years",ds,"cvd"))
# ratio of the cardiovascular to the noncardiovascular hazard ratio (stacked data)
rt <- function(x, terms) { L <- rbind(copy(D)[,`:=`(ev=cvd,ty=0)],copy(D)[,`:=`(ev=ncv,ty=1)]); L[, id:=SEQN]
  dl <- subset(svydesign(~psu,strata=~interaction(y,strat,drop=TRUE),weights=~wt,data=L,nest=TRUE), ok%in%TRUE)
  m <- svycoxph(as.formula(paste0("Surv(t,ev)~",x,"+",x,":ty+(",base,")+(",base,"):ty+strata(ty)")),design=dl)
  k <- grep("ty",grep(x,names(coef(m)),value=TRUE),value=TRUE); r <- row(m,k,"Noncardiovascular to cardiovascular ratio",dl,"ratio"); r }
R <- rbind(R, rt("mob"))
# analyses not specified before the study: smoking history, illness at entry, later follow-up, body mass index, selection, and Model 2 where depressive symptoms were measured
Z <- copy(D)[, `:=`(ever=as.integer(smkh != "Never"), five=5, eligible=inc & elig %in% 1 & !is.na(mo) & !is.na(mob))]
z <- which(is.finite(Z$bmi)); b <- ns(Z$bmi[z], knots=quantile(A$bmi,c(1/3,2/3)), Boundary.knots=range(A$bmi)); for (j in 1:3) set(Z, z, paste0("B",j), b[,j])
de2 <- svydesign(~psu, strata=~interaction(y,strat,drop=TRUE), weights=~wt, data=Z, nest=TRUE); cx <- subset(de2, ok %in% TRUE); ce <- subset(de2, eligible %in% TRUE); N <- list()
for (o in oc) { d <- subset(cx, t>5); m <- svycoxph(as.formula(paste0("Surv(five,t,",o,")~mob+",base)),design=d); N[[length(N)+1]] <- row(m,"mob","First 5 years of follow-up excluded",d,o)
  d <- subset(cx, ca%in%0 & copdx%in%0 & hosp%in%2); N[[length(N)+1]] <- row(fit(o,"mob",base,d),"mob","Cancer, lung disease or hospital stay excluded",d,o)
  d <- subset(cx, ever%in%1); N[[length(N)+1]] <- row(fit(o,"mob",base,d),"mob","Former or current smokers",d,o)
  N[[length(N)+1]] <- row(fit(o,"mob*ever",base,cx),"mob:ever","Interaction: smoking history",cx,o)
  N[[length(N)+1]] <- row(fit(o,"mob",paste0(base,"+B1+B2+B3"),cx),"mob","Body mass index added",cx,o)
  N[[length(N)+1]] <- row(fit(o,"mob",paste0("female+",ag),ce),"mob","Age and sex only, all eligible adults",ce,o)
  N[[length(N)+1]] <- row(fit(o,"mob",adj2,c3),"mob","Model 2, Model 3 participants",c3,o) }
R <- rbind(R, rbindlist(N))
saveRDS(R,"results/models.rds"); fwrite(R,"results/models.csv")
saveRDS(list(D=D,kp=kp,bp=bp,ka=ka,ba=ba),"results/setup.rds")
print(R[,.(analysis=substr(analysis,1,52),outcome,term,n,events,est=sprintf("%.2f (%.2f-%.2f)",hr,lo,hi),p=signif(p,2))],nrows=300)
ev <- function(h) h+sqrt(h*(h-1)); r <- R[analysis=="Primary model"&outcome=="cvd"]; cat("E-value",ev(r$hr),ev(max(1,r$lo)),"\n")
