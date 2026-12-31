# Depressive symptoms: cycle in which the questionnaire was not used, item nonresponse in the later cycles, and imputation restricted to the cycles that used it
suppressPackageStartupMessages({library(data.table);library(survey);library(mice);library(survival)}); options(survey.lonely.psu="adjust")
D <- readRDS("results/setup.rds")$D; A <- D[ok==TRUE]
N <- A[, .(participants=.N, not_administered=sum(y==2003), no_score=sum(y>2003&is.na(phq)), scored=sum(!is.na(phq)), cvd=sum(cvd), cvd_not_administered=sum(cvd[y==2003]), cvd_no_score=sum(cvd[y>2003&is.na(phq)]), cvd_scored=sum(cvd[!is.na(phq)])), by=.(mob)]; N <- rbind(N, N[, lapply(.SD,sum)][, mob := -1]); fwrite(N,"results/phq_missing.csv"); print(N)
B <- A[y>2003]; Z <- B[,.(mob,L1,L2,L3,G1,G2,G3,female,race4,edu3,pir,smkh,copdx=factor(copdx),ca=factor(ca),phq,arth=factor(arth),adl=factor(adl),lw=log(wt),yr=factor(y),cvd=factor(cvd),ncv=factor(ncv))]
na <- function(ev) { f <- survfit(Surv(B$t,ev)~1); approx(f$time,f$cumhaz,B$t,rule=2,method="constant")$y }; Z[, `:=`(n1=na(B$cvd),n2=na(B$ncv))]
im <- mice(Z, m=20, maxit=10, seed=20261231, printFlag=FALSE)
a2 <- "race4+edu3+pir+smkh+copdx+ca"; bs <- "mob+L1+L2+L3+G1+G2+G3+female"
pl <- function(o, adj, lab) { r <- sapply(1:20, function(i) { z <- complete(im,i); d <- copy(D); k <- match(B$SEQN,d$SEQN); for (v in c("pir","phq")) d[k,(v):=z[[v]]]; for (v in c("copdx","ca")) d[k,(v):=as.numeric(as.character(z[[v]]))]; for (v in c("edu3","smkh")) d[k,(v):=z[[v]]]; e <- subset(svydesign(~psu,strata=~interaction(y,strat,drop=TRUE),weights=~wt,data=d,nest=TRUE), ok%in%TRUE&y>2003); m <- svycoxph(as.formula(paste0("Surv(t,",o,")~",bs,adj)),design=e); c(coef(m)[1],vcov(m)[1,1],m$n,m$nevent,degf(e)) })
  u <- pool.scalar(r[1,],r[2,],n=r[5,1]+1,k=1); q <- qt(.975,u$df); data.table(outcome=o,model=lab,n=r[3,1],events=r[4,1],hr=exp(u$qbar),lo=exp(u$qbar-q*sqrt(u$t)),hi=exp(u$qbar+q*sqrt(u$t)),fmi=u$fmi) }
M <- rbindlist(lapply(c("cvd","ncv"), function(o) rbind(pl(o,"","Primary model"),pl(o,paste0("+",a2),"Model 2"),pl(o,paste0("+",a2,"+phq"),"Model 3")))); fwrite(M,"results/imputation_2005_2018.csv"); print(M)
