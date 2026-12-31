# Underlying causes behind the two groups of deaths: cause-specific hazard ratios and the standardized 10-year risk of each cause, all other causes competing; jackknife intervals
suppressPackageStartupMessages({library(data.table);library(survey);library(survival)}); options(survey.lonely.psu="adjust")
D <- readRDS("results/setup.rds")$D
# influenza or pneumonia (8) and unintentional injury (4) had few deaths and are kept with the residual group (10)
gp <- list(`Heart disease`=1, `Cerebrovascular disease`=5, Cancer=2, `Chronic lower respiratory disease`=3, `Diabetes or kidney disease`=c(7,9), `Alzheimer disease`=6, `All other causes`=c(4,8,10))
for (i in seq_along(gp)) D[, paste0("k",i) := as.integer(dth==1 & cause%in%gp[[i]])]
stopifnot(D[ok==TRUE, all(rowSums(.SD)==dth), .SDcols=paste0("k",seq_along(gp))])
des <- svydesign(~psu, strata=~interaction(y,strat,drop=TRUE), weights=~wt, data=D, nest=TRUE); co <- subset(des, ok%in%TRUE); q <- qt(.975, degf(co))
H <- rbindlist(lapply(seq_along(gp), function(i) { m <- svycoxph(as.formula(paste0("Surv(t,k",i,")~mob+L1+L2+L3+G1+G2+G3+female")),design=co); b <- coef(m)[1]; e <- sqrt(vcov(m)[1,1]); v <- D[ok==TRUE][[paste0("k",i)]]; g <- D[ok==TRUE]$mob; data.table(cause=names(gp)[i],deaths_none=sum(v[g==0]),deaths_any=sum(v[g==1]),hr=exp(b),lo=exp(b-q*e),hi=exp(b+q*e)) }))
rep <- as.svrepdesign(des, type="JKn", compress=FALSE); W <- weights(rep,"analysis"); scl <- rep$scale*rep$rscales; k <- which(D$ok%in%TRUE); A <- D[k]; W <- W[k,]; w0 <- A$wt; A[, w := NULL]
X <- as.matrix(A[,.(mob,L1,L2,L3,G1,G2,G3,female)]); tt <- sort(unique(A$t[A$dth==1 & A$t<=10])); n <- length(tt); o <- order(-A$t); pos <- findInterval(-tt,-A$t[o]); slot <- match(A$t,tt,nomatch=0); K <- length(gp)
f <- function(w) { v <- w>0; h <- lapply(seq_len(K), function(i) { ev <- A[[paste0("k",i)]]; b <- coef(coxph(Surv(A$t[v],ev[v])~X[v,],weights=w[v])); r <- w*exp(drop(X%*%b)); d <- as.vector(rowsum(c(w*ev,0*(0:n)),c(slot,0:n)))[-1]; list(b=b,h=d/cumsum(r[o])[pos]) })
  out <- lapply(0:1, function(g) { Z <- X; Z[,1] <- g; r <- lapply(h,function(a) exp(drop(Z%*%a$b))); C <- 0; for (i in seq_len(K)) C <- C+outer(r[[i]],c(0,cumsum(h[[i]]$h))[1:n]); S <- exp(-C); vapply(seq_len(K), function(i) sum(colSums(w*S*r[[i]])*h[[i]]$h)/sum(w), 0) }); d <- out[[2]]-out[[1]]; c(out[[1]],out[[2]],d,d/sum(d)) }
est <- f(w0); TH <- do.call(cbind, parallel::mclapply(seq_len(ncol(W)),function(j) f(W[,j]),mc.cores=parallel::detectCores())); se <- sqrt(rowSums(sweep((TH-est)^2,2,scl,"*")))
g <- function(j) (1:K)+(j-1)*K; H[, `:=`(risk_none=est[g(1)],risk_any=est[g(2)],diff=est[g(3)],diff_lo=est[g(3)]-q*se[g(3)],diff_hi=est[g(3)]+q*se[g(3)],share=est[g(4)],share_lo=est[g(4)]-q*se[g(4)],share_hi=est[g(4)]+q*se[g(4)])]
fwrite(H,"results/causes.csv"); print(H[,.(cause,deaths_none,deaths_any,hr=sprintf("%.2f (%.2f-%.2f)",hr,lo,hi),none=round(100*risk_none,2),any=round(100*risk_any,2),diff=sprintf("%.2f (%.2f to %.2f)",100*diff,100*diff_lo,100*diff_hi),share=round(100*share,1))]); cat(sum(H$diff)*100,"\n")
