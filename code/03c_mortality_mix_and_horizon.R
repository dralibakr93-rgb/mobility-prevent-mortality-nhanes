# Total mortality and its split by cause with and without limitation, 5-year risks, and 10-year risks without the proportional hazards assumption for limitation; jackknife intervals
suppressPackageStartupMessages({library(data.table);library(survey);library(survival)}); options(survey.lonely.psu="adjust")
D <- readRDS("results/setup.rds")$D
des <- svydesign(~psu, strata=~interaction(y,strat,drop=TRUE), weights=~wt, data=D, nest=TRUE)
rep <- as.svrepdesign(des, type="JKn", compress=FALSE); W <- weights(rep, "analysis"); scl <- rep$scale*rep$rscales
k <- which(D$ok %in% TRUE); A <- D[k]; W <- W[k,]; w0 <- A$wt; A[, w := NULL]; q <- qt(.975, degf(subset(des, ok %in% TRUE)))
Z <- as.matrix(A[,.(L1,L2,L3,G1,G2,G3,female)]); tt <- sort(unique(A$t[A$dth==1 & A$t<=10])); n <- length(tt); o <- order(-A$t); pos <- findInterval(-tt, -A$t[o]); slot <- factor(match(A$t, tt, nomatch=0), levels=0:n)
ev_at <- function(x) as.vector(rowsum(c(x, 0*(0:n)), c(as.integer(as.character(slot)), 0:n)))[-1]
# hazards by limitation: one common baseline (sep=FALSE) or a separate baseline in each group (sep=TRUE); events after `end` years are censored when the coefficients are estimated
hz <- function(ev, w, sep, end) { v <- w>0; tm <- pmin(A$t,end); e <- ev*(A$t<=end)
  f <- if (sep) coxph(Surv(tm[v],e[v]) ~ Z[v,]+strata(A$mob[v]), weights=w[v]) else coxph(Surv(tm[v],e[v]) ~ A$mob[v]+Z[v,], weights=w[v]); b <- coef(f); bz <- if (sep) b else b[-1]; bm <- if (sep) 0 else b[1]; r <- exp(drop(Z%*%bz)); out <- list(r=r)
  for (g in 0:1) { if (sep) { u <- w*r*(A$mob==g); out[[paste0("h",g)]] <- ev_at(w*ev*(A$mob==g))/cumsum(u[o])[pos] } else { u <- w*r*exp(bm*A$mob); out[[paste0("h",g)]] <- exp(bm*g)*ev_at(w*ev)/cumsum(u[o])[pos] } }; out }
risk <- function(w, sep=FALSE, end=Inf, H=c(5,10)) { a <- hz(A$cvd,w,sep,end); b <- hz(A$ncv,w,sep,end); res <- c()
  for (g in 0:1) { h1 <- a[[paste0("h",g)]]; h2 <- b[[paste0("h",g)]]; h1[!is.finite(h1)] <- 0; h2[!is.finite(h2)] <- 0; C1 <- c(0,cumsum(h1))[1:n]; C2 <- c(0,cumsum(h2))[1:n]; S <- exp(-(outer(a$r,C1)+outer(b$r,C2))); m1 <- colSums(w*S*a$r)*h1/sum(w); m2 <- colSums(w*S*b$r)*h2/sum(w); for (x in H) res <- c(res, sum(m1[tt<=x]), sum(m2[tt<=x])) }; res }
nm1 <- c("CVD None 5","Non-CVD None 5","CVD None 10","Non-CVD None 10","CVD Any 5","Non-CVD Any 5","CVD Any 10","Non-CVD Any 10")
sum1 <- function(r) { names(r) <- nm1; g <- function(x) r[[x]]; z <- c(); for (h in c(5,10)) { a <- g(paste("CVD None",h)); b <- g(paste("Non-CVD None",h)); c <- g(paste("CVD Any",h)); d <- g(paste("Non-CVD Any",h)); z <- c(z, a, b, c, d, c-a, d-b, a+b, c+d, c+d-a-b, b/(a+b), d/(c+d), (d-b)/(c+d-a-b), (d/(c+d))-(b/(a+b))) }; z }
lab <- as.vector(outer(c("CVD None","Non-CVD None","CVD Any","Non-CVD Any","CVD difference","Non-CVD difference","Any cause None","Any cause Any","Any cause difference","Non-CVD share None","Non-CVD share Any","Non-CVD share of the excess","Share difference"), c("5 years","10 years"), paste, sep=" | "))
th <- function(w) c(sum1(risk(w)), sum1(risk(w,sep=TRUE)), sum1(risk(w,end=10))); est <- th(w0)
TH <- do.call(cbind, parallel::mclapply(seq_len(ncol(W)), function(j) th(W[,j]), mc.cores=parallel::detectCores())); se <- sqrt(rowSums(sweep((TH-est)^2, 2, scl, "*")))
R <- data.table(model=rep(c("Primary","Separate baseline hazards","Follow-up to 10 years"),each=length(lab)), measure=rep(lab,3), est, se); lg <- grepl("^(CVD|Non-CVD|Any cause) (None|Any)|share (None|Any)", R$measure)
R[, `:=`(lo=fifelse(lg, plogis(qlogis(est)-q*se/(est*(1-est))), est-q*se), hi=fifelse(lg, plogis(qlogis(est)+q*se/(est*(1-est))), est+q*se))]
P <- fread("results/absolute_risk.csv"); chk <- c("CVD None","Non-CVD None","CVD Any","Non-CVD Any"); stopifnot(max(abs(P[match(chk,measure)]$est-R[model=="Primary"][match(paste(chk,"| 10 years"),measure)]$est))<1e-8, max(abs(P[match(chk,measure)]$se-R[model=="Primary"][match(paste(chk,"| 10 years"),measure)]$se))<1e-8)
fwrite(R,"results/mortality_mix.csv"); print(R[,.(model,measure,pct=sprintf("%.1f (%.1f to %.1f)",100*est,100*lo,100*hi))],nrows=200)
