# Figures 1 to 4, drawn from the saved results
source("code/05_figure_setup.R")
R <- fread("results/absolute_risk.csv"); A <- readRDS("results/setup.rds")$D[ok==TRUE]; f <- readRDS("results/flow.rds")
# Figure 1, participant flow
bx <- function(x,y,w,h,t) list(annotate("rect",xmin=x-w/2,xmax=x+w/2,ymin=y-h/2,ymax=y+h/2,fill="white",colour="black",linewidth=.35),annotate("text",x=x,y=y,label=t,size=pt(8.1),family=fam,colour="black",lineheight=1.05))
ar <- function(x,y,xe,ye) annotate("segment",x=x,y=y,xend=xe,yend=ye,linewidth=.35,arrow=arrow(length=unit(1.6,"mm"),type="closed"))
yy <- c(94,71,48,25,5)
F1 <- ggplot()+xlim(0,100)+ylim(-2,101)+theme_void()+
 bx(30,yy[1],50,11,sprintf("NHANES 2003 to 2018, examined\nand aged 60 to 79 years (n = %s)",fm(f["age"])))+bx(30,yy[2],50,11,sprintf("No history of cardiovascular\ndisease (n = %s)",fm(f["nocvd"])))+bx(30,yy[3],50,11,sprintf("PREVENT inputs complete\n(n = %s)",fm(f["inputs"])))+bx(30,yy[4],50,11,sprintf("Inputs within the PREVENT ranges\n(n = %s)",fm(f["range"])))+bx(30,yy[5],50,12,sprintf("Analyzed (n = %s)\n%s with and %s without mobility limitation",fm(f["final"]),fm(sum(A$mob)),fm(sum(A$mob==0))))+
 ar(30,yy[1]-5.5,30,yy[2]+5.5)+ar(30,yy[2]-5.5,30,yy[3]+5.5)+ar(30,yy[3]-5.5,30,yy[4]+5.5)+ar(30,yy[4]-5.5,30,yy[5]+6)+
 bx(79,82.5,40,10,sprintf("Cardiovascular disease reported\nor history unknown (n = %s)",fm(f["age"]-f["nocvd"])))+bx(79,59.5,40,10,sprintf("At least 1 PREVENT input missing\n(n = %s)",fm(f["nocvd"]-f["inputs"])))+bx(79,36.5,40,10,sprintf("At least 1 input outside the\nPREVENT ranges (n = %s)",fm(f["inputs"]-f["range"])))+bx(79,15,40,13,sprintf("Not eligible for mortality linkage\nor height missing (n = %s)\nMobility not classifiable (n = %s)",fm(f["range"]-f["linked"]),fm(f["linked"]-f["final"])))+
 ar(30,82.5,59,82.5)+ar(30,59.5,59,59.5)+ar(30,36.5,59,36.5)+ar(30,15,59,15)
save(F1,"Figure 1",150,125)
# Figure 2, standardized 10-year cumulative incidence (A, B), deaths within 10 years by cause (C) and differences by underlying cause (D)
C <- fread("results/curves.csv"); C[, g := factor(group,c("None","Any"))]
nr <- rbindlist(lapply(seq(0,10,2.5),function(k) A[,.(time=k,n=sum(t>=k)),by=mob])); nr[, y := ifelse(mob==1,-6.6,-8.1)]
pan <- function(cs,tag,ttl,gap,lm) { d <- C[cause==cs]; e <- R[measure%in%paste(cs,c("None","Any"))][, g := factor(sub(".* ","",measure),c("None","Any"))][, `:=`(est=100*est,lo=100*lo,hi=100*hi,x=ifelse(g=="Any",10.5,10.95))]
 e[, lab := sprintf("%s\n%.1f%% (%.1f to %.1f)",ifelse(g=="Any","Limitation","No limitation"),est,lo,hi)]
 ggplot(d,aes(time,100*est,colour=g,linetype=g))+geom_line(linewidth=.8)+geom_segment(data=e,aes(x=x,xend=x,y=lo,yend=hi,colour=g),linetype="solid",linewidth=.55)+geom_point(data=e,aes(x,est,colour=g),shape=15,size=1.35)+
 geom_segment(data=e,aes(x=x-.13,xend=x+.13,y=lo,yend=lo,colour=g),linetype="solid",linewidth=.55)+geom_segment(data=e,aes(x=x-.13,xend=x+.13,y=hi,yend=hi,colour=g),linetype="solid",linewidth=.55)+
 geom_text(data=e,aes(x=11.45,y=est+ifelse(g=="Any",gap,-gap),label=lab,colour=g),hjust=0,size=pt(8),family=fam,lineheight=.98)+scale_colour_manual(values=c(None=dk,Any=navy))+scale_linetype_manual(values=c(None="42",Any="solid"))+
 geom_text(data=nr,aes(time,y,label=fm(n)),inherit.aes=FALSE,size=pt(8),family=fam,colour=ink)+annotate("text",x=-1.35,y=c(-5.1,-6.6,-8.1),label=if(tag=="A") c("No. at risk","Limitation","No limitation") else "",hjust=1,size=pt(8),family=fam,colour=ink)+
 annotate("text",x=0,y=23.6,label=ttl,hjust=0,size=pt(9),family=fam,fontface="bold",colour=ink)+annotate("text",x=-1.9,y=23.6,label=tag,hjust=0,size=pt(11),family=fam,fontface="bold",colour=ink)+
 scale_x_continuous(breaks=seq(0,10,2.5),labels=c("0","2.5","5","7.5","10"),expand=c(0,0))+scale_y_continuous(breaks=seq(0,20,5),expand=c(0,0))+coord_cartesian(ylim=c(0,21.5),xlim=c(0,11),clip="off")+labs(x="Years since examination",y="Cumulative incidence, %")+
 theme_classic(base_size=9,base_family=fam)+theme(axis.line=element_line(linewidth=.35,colour=ink),axis.ticks=element_line(linewidth=.35,colour=ink),axis.text=element_text(size=8,colour=ink),axis.title=element_text(size=8.5,colour=ink),axis.title.x=element_text(hjust=.45),legend.position="none",plot.margin=margin(22,76,42,lm)) }
top <- pan("CVD","A","Cardiovascular death",.75,46)|pan("Non-CVD","B","Noncardiovascular death",0,14)
# panel C, deaths per 100 adults split by cause; the bars are parts of a whole
X <- fread("results/mortality_mix.csv")[model=="Primary" & grepl("10 years$",measure)][, m := sub(" \\| 10 years","",measure)]; x <- function(k) X[match(k,m)]$est*100
H2 <- 104; other <- "#CFCCC6"; bh <- 5.4; b0 <- 44; sc <- 3.05; cb <- data.table(lab=c("Limitation","No limitation","Difference"),cv=x(c("CVD Any","CVD None","CVD difference")),ot=x(c("Non-CVD Any","Non-CVD None","Non-CVD difference")),all=x(c("Any cause Any","Any cause None","Any cause difference")),y=H2-c(18,25,33))
sh <- X[match(c("Non-CVD share Any","Non-CVD share None","Non-CVD share of the excess"),m)]; cb[, sh := sprintf("%.0f%% (%.0f to %.0f)",100*sh$est,100*sh$lo,100*sh$hi)]
lw <- ggplot()+tx(.6,H2-5.5,"C",11,0,"bold")+tx(7,H2-5.6,"Deaths within 10 years per 100 adults",9,0,"bold")+
 annotate("rect",xmin=b0,xmax=b0+2.6,ymin=H2-13.5,ymax=H2-10.9,fill=navy)+tx(b0+4,H2-12.2,"Cardiovascular",8,0)+annotate("rect",xmin=b0+28,xmax=b0+30.6,ymin=H2-13.5,ymax=H2-10.9,fill=other)+tx(b0+32,H2-12.2,"Other causes",8,0)+
 tx(137,H2-12.2,"All causes",8,1)+tx(177.8,H2-12.2,"Other causes, % (95% CI)",8,1)+
 geom_rect(data=cb,aes(xmin=b0,xmax=b0+sc*cv,ymin=y-bh/2,ymax=y+bh/2),fill=navy)+geom_rect(data=cb,aes(xmin=b0+sc*cv,xmax=b0+sc*(cv+ot),ymin=y-bh/2,ymax=y+bh/2),fill=other)+
 tx(b0+sc*cb$cv/2,cb$y,sprintf("%.1f",cb$cv),8,.5,col="white")+tx(b0+sc*(cb$cv+cb$ot/2),cb$y,sprintf("%.1f",cb$ot),8)+tx(1,cb$y,cb$lab,8,0)+tx(137,cb$y,sprintf("%.1f",cb$all),8,1)+tx(177.8,cb$y,cb$sh,8,1)
# panel D, difference in the 10-year risk of each underlying cause, any cause last
K <- fread("results/causes.csv"); M <- fread("results/models.csv"); ac <- X[m=="Any cause difference"]; mm <- M[analysis=="Primary model"&outcome=="dth"]
y0 <- H2-57; rh <- 4.75; K[, y := y0-(.I-.5)*rh]; yo <- y0-nrow(K)*rh-1.2-2.8; p0 <- 93; p1 <- 126; lm2 <- c(-1,13.6); px2 <- function(v) p0+(v-lm2[1])/diff(lm2)*(p1-p0)
K[, `:=`(xe=px2(100*diff),xa=px2(100*diff_lo),xb=px2(100*diff_hi))][, s := pmax(.7,pmin(1.7,xb-xa-1.05))]; o <- data.table(xe=px2(100*ac$est),xa=px2(100*ac$lo),xb=px2(100*ac$hi)); o[, s := pmin(2.7,xb-xa-1.05)]
cat(sprintf("Figure 2D: rows %d, data %.2f to %.2f, axis %.1f to %.1f, narrowest interval %.2f mm (%s)\n",nrow(K)+1L,100*min(K$diff_lo),100*ac$hi,lm2[1],lm2[2],min(K$xb-K$xa),K$cause[which.min(K$xb-K$xa)]))
cap <- function(d,h,col,w) list(annotate("segment",x=c(d$xa,d$xb),xend=c(d$xa,d$xb),y=rep(d$y,2)-h,yend=rep(d$y,2)+h,colour=col,linewidth=w)); o[, y := yo]
lw <- lw+tx(.6,y0+13.1,"D",11,0,"bold")+tx(7,y0+13,"Difference in 10-year risk by underlying cause",9,0,"bold")+tx(76.5,y0+7.6,"Deaths",8)+tx(c(72,90),y0+3.2,c("Limitation","No limitation"),8,1)+tx(151,y0+7.6,"Percentage points",8,1)+tx(151,y0+3.2,"(95% CI)",8,1)+tx(177.8,y0+7.6,"Hazard ratio",8,1)+tx(177.8,y0+3.2,"(95% CI)",8,1)+
 annotate("rect",xmin=0,xmax=178,ymin=yo-2.7,ymax=yo+2.7,fill="#FBECE5")+annotate("segment",x=0,xend=178,y=yo+2.9,yend=yo+2.9,colour=ink,linewidth=.45)+annotate("segment",x=px2(0),xend=px2(0),y=y0,yend=yo-2.9,linetype="22",colour=grey,linewidth=.4)+
 geom_segment(data=K,aes(x=xa,xend=xb,y=y,yend=y),colour=navy,linewidth=.45)+geom_tile(data=K,aes(xe,y,width=s,height=s),fill=navy)+cap(K,.62,navy,.45)+
 geom_segment(data=o,aes(x=xa,xend=xb,y=yo,yend=yo),colour=brick,linewidth=.75)+geom_tile(data=o,aes(xe,yo,width=s,height=s),fill=brick)+cap(o,.95,brick,.75)+
 tx(1,K$y,K$cause,8,0)+tx(72,K$y,K$deaths_any,8,1)+tx(90,K$y,K$deaths_none,8,1)+tx(151,K$y,sprintf("%.1f (%.1f to %.1f)",100*K$diff,100*K$diff_lo,100*K$diff_hi)|>sub(pattern="^-0\\.0 ",replacement="0.0 ")|>gsub(pattern="-",replacement="\u2212"),8,1)+tx(177.8,K$y,sprintf("%.2f (%.2f to %.2f)",K$hr,K$lo,K$hi),8,1)+
 tx(1,yo,"Any cause",8.5,0,"bold",brick)+tx(72,yo,fm(sum(A$dth[A$mob==1])),8.5,1,"bold",brick)+tx(90,yo,fm(sum(A$dth[A$mob==0])),8.5,1,"bold",brick)+tx(151,yo,sprintf("%.1f (%.1f to %.1f)",100*ac$est,100*ac$lo,100*ac$hi),8.5,1,"bold",brick)+tx(177.8,yo,sprintf("%.2f (%.2f to %.2f)",mm$hr,mm$lo,mm$hi),8.5,1,"bold",brick)+
 annotate("segment",x=p0,xend=p1,y=yo-3.1,yend=yo-3.1,colour=ink,linewidth=.35)+annotate("segment",x=px2(c(0,5,10)),xend=px2(c(0,5,10)),y=yo-3.1,yend=yo-4,colour=ink,linewidth=.35)+tx(px2(c(0,5,10)),yo-5.6,c("0","5","10"),8)+canvas(178,H2)
F2 <- wrap_elements(full=top)/wrap_elements(full=lw+theme(plot.margin=margin(0,0,0,0)))+plot_layout(heights=c(92,H2)); save(F2&theme(plot.margin=margin(0,0,0,0)),"Figure 2",178,92+H2)
# Figure 3, observed 10-year mortality by PREVENT risk and degree of difficulty
cells <- fread("results/cells.csv")
K <- R[grepl("\\| (CVD|Non-CVD)$",measure)][, c("b","l","cause") := tstrsplit(measure," \\| ")]
K <- merge(K, cells, by=c("b","l")); K[, d := ifelse(cause=="CVD",cvd10,ncv10)][, p := 100*est]
K[, lab := fcase(d<5,"NR", d<10,sprintf("%.1f%%\u2020",p), d>=10,sprintf("%.1f%%",p))]
K[d<5, p := NA]
W <- 178; H <- 94; tw <- 16.6; th <- 13; g <- 1; x0 <- c(CVD=25.5,`Non-CVD`=103.5)
cx <- c(`<7.5%`=0,`7.5% to <15%`=tw+g,`>=15%`=2*(tw+g),All=3*(tw+g)+1.6); ytop <- 76
ry <- c(None=0,Some=th+g,Much=2*(th+g),Any=3*(th+g)+1.6)
K[, xl := x0[cause]+cx[b]][, yt := ytop-ry[l]]
up <- 34; tr <- function(v) sqrt(v)
K[, dark := !is.na(p) & p>=20]
F3 <- ggplot(K)+geom_rect(data=K[!is.na(p)],aes(xmin=xl,xmax=xl+tw,ymin=yt-th,ymax=yt,fill=tr(p)))+
  geom_rect(data=K[is.na(p)],aes(xmin=xl+.15,xmax=xl+tw-.15,ymin=yt-th+.15,ymax=yt-.15),fill="white",colour="#C9C8C4",linewidth=.35)+
  geom_text(aes(xl+tw/2,yt-4.7,label=lab,colour=dark),size=pt(10.5),fontface="bold",family=fam)+
  geom_text(aes(xl+tw/2,yt-9.6,label=paste0(d,"/",fm(n)),colour=dark),size=pt(8),family=fam)+
  scale_colour_manual(values=c(`FALSE`=ink,`TRUE`="white"),guide="none")+scale_fill_gradient(low=cream,high=brick,limits=tr(c(1,up)),guide="none")
for (k in names(x0)) { a <- x0[[k]]; F3 <- F3+tx(a+cx+tw/2,ytop+3.3,c("<7.5%","7.5 to <15%","\u226515%","All"),8)+tx(a+(3*tw+2*g)/2,ytop+8.2,"PREVENT 10-year risk of total CVD",8)+
    tx(a-.2,ytop+14,c(CVD="Death from cardiovascular causes",`Non-CVD`="Death from other causes")[[k]],9,0,"bold") }
F3 <- F3+tx(23.5,ytop-ry-th/2,c("No limitation","Some\ndifficulty","Severe\ndifficulty","Any\nlimitation"),8,1)+tx(c(x0[[1]]-6,x0[[2]]-6),ytop+14.1,c("A","B"),11,0,"bold")
# shared colour bar
bx <- 62; bw <- 54; pos <- function(v) bx+bw*(tr(v)-tr(1))/(tr(up)-tr(1))
F3 <- F3+annotation_raster(bar(cream,brick),bx,bx+bw,5.6,8.2,interpolate=TRUE)+annotate("segment",x=pos(c(2,5,10,20,30)),xend=pos(c(2,5,10,20,30)),y=5.6,yend=8.2,colour="white",linewidth=.25)+
  tx(pos(c(2,5,10,20,30)),3.3,c("2%","5%","10%","20%","30%"),8)+tx(bx+bw/2,10.9,"10-year mortality",8)
F3 <- F3+canvas(W,H); save(F3,"Figure 3",W,H)
# Figure 4, further adjustment, subgroups, follow-up time, survey cycle and selection, overall result last
A <- rbind(fread("results/models.csv"),fread("results/further_checks.csv"))[outcome%in%c("cvd","ncv")&term=="mob"]; I <- fread("results/imputation.csv")[model=="Model 2"]; I2 <- fread("results/imputation_2005_2018.csv")[model=="Model 3"]
i1 <- merge(I[,.(analysis="Model 2, multiple imputation",outcome,hr,lo,hi)], A[analysis=="Primary model",.(outcome,n,events)], by="outcome"); i2 <- I2[,.(analysis="Model 3, multiple imputation, 2005 to 2018",outcome,n,events,hr,lo,hi)]
ii <- rbind(i1,i2,use.names=TRUE)[, se := (log(hi)-log(lo))/(2*1.98)]; A <- rbind(A[,.(analysis,outcome,n,events,hr,lo,hi,se)], ii[,.(analysis,outcome,n,events,hr,lo,hi,se)])
rows <- list(`Adjustment`=c("Age and sex only, all eligible adults"="Age and sex, all eligible adults","Age and sex only"="Age and sex, without PREVENT","Body mass index added"="Primary model and BMI","Primary model, Model 2 participants"="Primary model, Model 2 sample","Model 2"="Model 2","Model 2, multiple imputation"="Model 2, imputed covariates","Primary model, Model 3 participants"="Primary model, Model 3 sample","Model 2, Model 3 participants"="Model 2, Model 3 sample","Model 3"="Model 3","Model 3, multiple imputation, 2005 to 2018"="Model 3, imputed covariates"),
 `Subgroup`=c("Men"="Men","Women"="Women","Age 60 to 69"="Age 60 to 69 years","Age 70 to 79"="Age 70 to 79 years","Never smokers"="Never smoked","Former or current smokers"="Former or current smoking"),
 `Excluded because of illness or treatment`=c("Arthritis excluded"="Arthritis","Limitation from musculoskeletal conditions only excluded"="Musculoskeletal causes only","Cancer history excluded"="Cancer","Chronic lung disease excluded"="Chronic lung disease","Hospital stay in past year excluded"="Hospital stay in past year","Cancer, lung disease or hospital stay excluded"="All three illness groups","Statin users excluded"="Statin use"),
 `Follow-up time`=c("First 5 years of follow-up only"="First 5 years only","First 10 years of follow-up only"="First 10 years only","First 2 years of follow-up excluded"="First 2 years excluded","First 5 years of follow-up excluded"="First 5 years excluded"),
 `Survey cycle`=c("Survey cycle added"="Cycle added to the model","2011 to 2014 excluded"="2011 to 2014 excluded","Cycles 2003 to 2010"="2003 to 2010 only","Cycles 2011 to 2018"="2011 to 2018 only","Cycles 2003 to 2008, 10 years"="2003 to 2008, first 10 years"),
 `Selection, reference risk and causes`=c("Any body mass index"="Any BMI included","Inputs outside PREVENT ranges set to the limit"="Inputs set to PREVENT limits","Weighted for the chance of being analyzed"="Weighted for selection","PREVENT ASCVD as anchor"="PREVENT risk of ASCVD","PREVENT heart failure as anchor"="PREVENT risk of heart failure","Age as the time scale"="Age as the time scale","Diabetes and kidney deaths counted as cardiovascular"="Wider cardiovascular definition"))
rh <- 4.35; W <- 178; nr <- sum(lengths(rows))+length(rows); H <- 14+nr*rh+1.5+6.4+10.5
L <- list(); yy <- H-14; heads <- list()
for (h in names(rows)) { heads[[h]] <- yy-rh/2-.15; yy <- yy-rh; for (k in names(rows[[h]])) { L[[length(L)+1]] <- data.table(analysis=k,lab=rows[[h]][[k]],y=yy-rh/2); yy <- yy-rh } }
yo <- yy-1.5-3.2; L <- rbindlist(L); P <- merge(L,A,by="analysis"); stopifnot(nrow(P)==2*nrow(L)); O <- A[analysis=="Primary model"]
px <- list(cvd=c(66,91),ncv=c(129,154)); dx <- c(cvd=64,ncv=127); hx <- c(cvd=115,ncv=177.8); lim <- log(c(.77,4.1)); fx <- function(o,v) mapply(function(a,b) px[[a]][1]+(log(b)-lim[1])/diff(lim)*diff(px[[a]]),o,v)
P[, over := hi>exp(lim[2])][, `:=`(xe=fx(outcome,hr),xa=fx(outcome,lo),xb=fx(outcome,pmin(hi,exp(lim[2]))))][, s := sqrt((1/se^2)/max(1/se^2)),by=outcome][, s := pmax(.7,pmin(1.0+.8*s,xb-xa-1.05))]
O[, `:=`(xe=fx(outcome,hr),xa=fx(outcome,lo),xb=fx(outcome,hi))][, s := pmin(2.8,xb-xa-1.05)]
for (o in c("cvd","ncv")) { z <- P[outcome==o]; cat(sprintf("Figure 4 %s: rows %d, data %.2f to %.2f, axis %.2f to %.2f, narrowest interval %.2f mm (%s), overall %.2f mm\n",o,nrow(z)+1L,min(z$lo),max(z$hi),exp(lim[1]),exp(lim[2]),min(z$xb-z$xa),z$lab[which.min(z$xb-z$xa)],O[outcome==o,xb-xa])) }
tb <- H-14; F4 <- ggplot()+annotate("rect",xmin=0,xmax=W,ymin=yo-3,ymax=yo+3,fill="#FBECE5")+annotate("segment",x=0,xend=W,y=yo+3.2,yend=yo+3.2,colour=ink,linewidth=.45)
for (o in c("cvd","ncv")) { z <- fx(o,1)
  F4 <- F4+annotate("segment",x=z,xend=z,y=tb,yend=yo-3.2,linetype="22",colour=grey,linewidth=.4)+
   annotate("segment",x=px[[o]][1],xend=px[[o]][2],y=yo-3.4,yend=yo-3.4,colour=ink,linewidth=.35)+annotate("segment",x=fx(o,1:4),xend=fx(o,1:4),y=yo-3.4,yend=yo-4.3,colour=ink,linewidth=.35)+tx(fx(o,1:4),yo-5.9,1:4,8)+tx(mean(px[[o]]),yo-9.2,"Hazard ratio",8) }
F4 <- F4+geom_segment(data=P[over==FALSE],aes(x=xa,xend=xb,y=y,yend=y),colour=navy,linewidth=.45)+geom_segment(data=P[over==TRUE],aes(x=xa,xend=xb,y=y,yend=y),colour=navy,linewidth=.45,arrow=arrow(length=unit(1.3,"mm"),type="closed"))+geom_tile(data=P,aes(xe,y,width=s,height=s),fill=navy)+
  geom_segment(data=P,aes(x=xa,xend=xa,y=y-.6,yend=y+.6),colour=navy,linewidth=.45)+geom_segment(data=P[over==FALSE],aes(x=xb,xend=xb,y=y-.6,yend=y+.6),colour=navy,linewidth=.45)+
  geom_text(data=P,aes(hx[outcome],y,label=sprintf("%.2f (%.2f to %.2f)",hr,lo,hi)),hjust=1,size=pt(8),family=fam,colour=ink)+geom_text(data=P,aes(dx[outcome],y,label=fm(events)),hjust=1,size=pt(8),family=fam,colour=ink)+
  geom_text(data=P[outcome=="cvd"],aes(52.5,y,label=fm(n)),hjust=1,size=pt(8),family=fam,colour=ink)+tx(2.5,L$y,L$lab,8,0)+tx(.5,unlist(heads),names(heads),8,0,"bold")+
  geom_segment(data=O,aes(x=xa,xend=xb,y=yo,yend=yo),colour=brick,linewidth=.75)+geom_tile(data=O,aes(xe,yo,width=s,height=s),fill=brick)+geom_segment(data=O,aes(x=xa,xend=xa,y=yo-.95,yend=yo+.95),colour=brick,linewidth=.75)+geom_segment(data=O,aes(x=xb,xend=xb,y=yo-.95,yend=yo+.95),colour=brick,linewidth=.75)+
  tx(hx[O$outcome],yo,sprintf("%.2f (%.2f to %.2f)",O$hr,O$lo,O$hi),8.5,1,"bold",brick)+tx(dx[O$outcome],yo,fm(O$events),8.5,1,"bold",brick)+tx(52.5,yo,fm(O$n[1]),8.5,1,"bold",brick)+tx(1,yo,"Overall, primary model",8.5,0,"bold",brick)+
  tx(c(52.5,64,115,127,177.8),H-10.9,c("n","Deaths","HR (95% CI)","Deaths","HR (95% CI)"),8,1)+tx(c(56,119),H-3.5,c("A","B"),11,0,"bold")+tx(c(60.5,123.5),H-3.6,c("Cardiovascular death","Noncardiovascular death"),9,0,"bold")+canvas(W,H)
cat("Figure 4 height",H,"mm\n"); save(F4,"Figure 4",W,H)
