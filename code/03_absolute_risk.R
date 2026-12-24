# Standardized 10-year risks with competing causes, PREVENT-equivalent risk, observed risks by band; jackknife intervals
suppressPackageStartupMessages({library(data.table);library(survey);library(survival)}); options(survey.lonely.psu="adjust")
D <- readRDS("results/setup.rds")$D
des <- svydesign(~psu, strata=~interaction(y,strat,drop=TRUE), weights=~wt, data=D, nest=TRUE)
rep <- as.svrepdesign(des, type="JKn", compress=FALSE); W <- weights(rep, "analysis"); scl <- rep$scale*rep$rscales
k <- which(D$ok %in% TRUE); A <- D[k]; W <- W[k,]; w0 <- A$wt; A[, w := NULL]; df <- degf(subset(des, ok %in% TRUE)); q <- qt(.975, df); cat("replicates", ncol(W), "\n")
X <- as.matrix(A[,.(mob,L1,L2,L3,G1,G2,G3,female)]); H <- 10
A[, sm := as.integer(levn==1)][, sv := as.integer(levn==2)]; X3 <- as.matrix(A[,.(sm,sv,L1,L2,L3,G1,G2,G3,female)])
tt <- sort(unique(A$t[A$dth==1 & A$t<=H]))
haz <- function(X, ev, w) { v <- w>0; f <- coxph(Surv(A$t[v], ev[v]) ~ X[v,], weights=w[v], ties="efron", x=FALSE); b <- coef(f); r <- w*exp(drop(X %*% b))
  o <- order(-A$t); cr <- cumsum(r[o]); at <- cr[findInterval(-tt, -A$t[o])]; d <- as.vector(rowsum(c(w*ev, 0*tt), factor(match(c(A$t,tt), tt, nomatch=0), levels=0:length(tt)), reorder=TRUE))
  list(b=b, h=d[-1]/at) }
cif <- function(X, ex, w, curve=FALSE) { h1 <- haz(X,A$cvd,w); h2 <- haz(X,A$ncv,w); out <- list(); ncx <- ncol(ex[[1]])
  for (g in seq_along(ex)) { Z <- X; Z[,seq_len(ncx)] <- ex[[g]][rep(1,nrow(X)),]; r1 <- exp(drop(Z%*%h1$b)); r2 <- exp(drop(Z%*%h2$b))
    C1 <- c(0,cumsum(h1$h)); C2 <- c(0,cumsum(h2$h)); n <- length(tt); S <- exp(-(outer(r1,C1[1:n])+outer(r2,C2[1:n])))
    m1 <- colSums(w*S*r1)*h1$h/sum(w); m2 <- colSums(w*S*r2)*h2$h/sum(w); out[[g]] <- if (curve) cbind(cumsum(m1),cumsum(m2)) else c(sum(m1),sum(m2)) }
  out }
E2 <- list(matrix(0),matrix(1)); E3 <- list(matrix(c(0,0),1),matrix(c(1,0),1),matrix(c(0,1),1))
eqv <- function(w, p=c(.05,.075,.10,.15,.20)) { b <- coef(coxph(Surv(A$t[w>0],A$cvd[w>0])~A$mob[w>0]+A$lp[w>0], weights=w[w>0])); plogis(qlogis(p)+b[1]/b[2]) }
band <- cut(A$total_cvd, c(0,.075,.15,1), right=FALSE, labels=c("<7.5%","7.5% to <15%",">=15%"))
aj <- function(i, w) { z <- which(i & w>0); o <- z[order(A$t[z])]; tm <- A$t[o]; ww <- w[o]; ar <- rev(cumsum(rev(ww))); u <- !duplicated(tm); idx <- cumsum(u); at <- ar[u]; d1 <- as.vector(rowsum(ww*A$cvd[o],idx)); d2 <- as.vector(rowsum(ww*A$ncv[o],idx)); s <- c(1,cumprod(1-(d1+d2)/at)); s <- s[-length(s)]; kk <- tm[u]<=H; c(sum((s*d1/at)[kk]), sum((s*d2/at)[kk])) }
ls <- c("None","Any","Some","Much"); cells <- CJ(b=c(levels(band),"All"), l=ls, sorted=FALSE)
ci <- function(j) { b <- cells$b[j]; (b=="All"|band==b) & (if (cells$l[j]=="Any") A$mob==1 else A$lev==cells$l[j]) }; I <- lapply(seq_len(nrow(cells)), ci)
km25 <- function(w) sapply(list(A$mob==0&A$ascvd>=.05, A$mob==1&A$ascvd>=.05), function(i) 1-{ z<-which(i&w>0); f<-survfit(Surv(A$t[z],A$dth[z])~1,weights=w[z]); 1-summary(f,times=2.5)$surv })
cst <- function(w) { v <- w>0; B <- A[v]; B$ww <- w[v]; g <- function(f) { m <- coxph(f, data=B, weights=ww); concordance(m, ymax=10)$concordance }
  a <- c(g(Surv(t,cvd)~lp), g(Surv(t,cvd)~lp+mob), g(Surv(t,cvd)~L1+L2+L3+G1+G2+G3+female), g(Surv(t,cvd)~mob+L1+L2+L3+G1+G2+G3+female)); c(a, a[2]-a[1], a[4]-a[3]) }
th <- function(w) { a <- unlist(cif(X,E2,w)); b <- unlist(cif(X3,E3,w)); c(a, a[3]-a[1], a[4]-a[2], b, b[3]-b[1], b[4]-b[2], b[5]-b[1], b[6]-b[2], eqv(w), unlist(lapply(I, aj, w=w)), km25(w)) }
nm <- c("CVD None","Non-CVD None","CVD Any","Non-CVD Any","CVD difference","Non-CVD difference","CVD None (degree)","Non-CVD None (degree)","CVD Some","Non-CVD Some","CVD Severe","Non-CVD Severe","CVD difference some","Non-CVD difference some","CVD difference severe","Non-CVD difference severe",
  paste("Equivalent of",c(5,7.5,10,15,20)), as.vector(t(outer(paste(cells$b,cells$l,sep=" | "),c("CVD","Non-CVD"),paste,sep=" | "))), "2.5-y survival None","2.5-y survival Any")
shr <- function(a) a[6]/(a[5]+a[6])               # noncardiovascular share of the 10-year excess
est <- c(th(w0), cst(w0)); est <- c(est, shr(est)); nm <- c(nm,"C PREVENT","C PREVENT + mobility","C PREVENT, age, sex","C PREVENT, age, sex + mobility","C change, PREVENT","C change, PREVENT, age, sex","Non-CVD share of the excess")
TH <- parallel::mclapply(seq_len(ncol(W)), function(j) { a <- c(th(W[,j]), cst(W[,j])); c(a, shr(a)) }, mc.cores=max(1,parallel::detectCores())); TH <- do.call(cbind, TH)
se <- sqrt(rowSums(sweep((TH-est)^2, 2, scl, "*")))
isp <- grepl("^(CVD|Non-CVD) (None|Any|Some|Severe)|Equivalent|\\||survival", nm)
lo <- ifelse(isp, plogis(qlogis(est)-q*se/(est*(1-est))), est-q*se); hi <- ifelse(isp, plogis(qlogis(est)+q*se/(est*(1-est))), est+q*se)
R <- data.table(measure=nm, est, se, lo, hi)
cells[, `:=`(n=sapply(I,sum), cvd10=sapply(I,function(i) sum(A$cvd[i]&A$t[i]<=H)), ncv10=sapply(I,function(i) sum(A$ncv[i]&A$t[i]<=H)), cvd=sapply(I,function(i) sum(A$cvd[i])), ncv=sapply(I,function(i) sum(A$ncv[i])))]
fwrite(R,"results/absolute_risk.csv"); fwrite(cells,"results/cells.csv")
# curves for the figure, any limitation
cv <- function(w) { a <- cif(X,E2,w,TRUE); i <- findInterval(seq(0,10,.25), tt); f <- function(m) rbind(0,m)[i+1,]; c(f(a[[1]]),f(a[[2]])) }
c0 <- cv(w0); CT <- do.call(cbind, parallel::mclapply(seq_len(ncol(W)), function(j) cv(W[,j]), mc.cores=parallel::detectCores())); sc <- sqrt(rowSums(sweep((CT-c0)^2,2,scl,"*"))); g <- seq(0,10,.25)
curves <- data.table(time=rep(g,4), group=rep(c("None","Any"),each=2*length(g)), cause=rep(rep(c("CVD","Non-CVD"),each=length(g)),2), est=c0, se=sc); curves[, `:=`(lo=pmax(0,est-q*se), hi=est+q*se)]; fwrite(curves,"results/curves.csv")
print(R[,.(measure,pct=sprintf("%.2f (%.2f to %.2f)",100*est,100*lo,100*hi))],nrows=100); print(cells)
