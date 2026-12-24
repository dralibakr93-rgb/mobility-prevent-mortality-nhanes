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
# Figure 2, standardized 10-year cumulative incidence, with the 10-year risk and its 95% CI at the right
C <- fread("results/curves.csv"); C[, g := factor(group,c("None","Any"))]
nr <- rbindlist(lapply(seq(0,10,2.5),function(k) A[,.(time=k,n=sum(t>=k)),by=mob])); nr[, y := ifelse(mob==1,-6.6,-8.1)]
pan <- function(cs,tag,ttl,gap,lm) { d <- C[cause==cs]; e <- R[measure%in%paste(cs,c("None","Any"))][, g := factor(sub(".* ","",measure),c("None","Any"))][, `:=`(est=100*est,lo=100*lo,hi=100*hi,x=ifelse(g=="Any",10.55,10.95))]
 e[, lab := sprintf("%s\n%.1f%% (%.1f to %.1f)",ifelse(g=="Any","Limitation","No limitation"),est,lo,hi)]
 ggplot(d,aes(time,100*est,colour=g,linetype=g))+geom_line(linewidth=.8)+geom_segment(data=e,aes(x=x,xend=x,y=lo,yend=hi,colour=g),linetype="solid",linewidth=.6)+geom_point(data=e,aes(x,est,colour=g),shape=15,size=1.9)+
 geom_text(data=e,aes(x=11.45,y=est+ifelse(g=="Any",gap,-gap),label=lab,colour=g),hjust=0,size=pt(8),family=fam,lineheight=.98)+scale_colour_manual(values=c(None=dk,Any=navy))+scale_linetype_manual(values=c(None="42",Any="solid"))+
 geom_text(data=nr,aes(time,y,label=fm(n)),inherit.aes=FALSE,size=pt(8),family=fam,colour=ink)+annotate("text",x=-1.35,y=c(-5.1,-6.6,-8.1),label=if(tag=="A") c("No. at risk","Limitation","No limitation") else "",hjust=1,size=pt(8),family=fam,colour=ink)+
 annotate("text",x=0,y=23.6,label=ttl,hjust=0,size=pt(9),family=fam,fontface="bold",colour=ink)+annotate("text",x=-1.9,y=23.6,label=tag,hjust=0,size=pt(11),family=fam,fontface="bold",colour=ink)+
 scale_x_continuous(breaks=seq(0,10,2.5),labels=c("0","2.5","5","7.5","10"),expand=c(0,0))+scale_y_continuous(breaks=seq(0,20,5),expand=c(0,0))+coord_cartesian(ylim=c(0,21.5),xlim=c(0,11),clip="off")+labs(x="Years since examination",y="Cumulative incidence, %")+
 theme_classic(base_size=9,base_family=fam)+theme(axis.line=element_line(linewidth=.35,colour=ink),axis.ticks=element_line(linewidth=.35,colour=ink),axis.text=element_text(size=8,colour=ink),axis.title=element_text(size=8.5,colour=ink),axis.title.x=element_text(hjust=.45),legend.position="none",plot.margin=margin(22,76,42,lm)) }
p <- pan("CVD","A","Cardiovascular death",.75,46)|pan("Non-CVD","B","Noncardiovascular death",0,14); save(p,"Figure 2",178,92)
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
for (k in names(x0)) { a <- x0[[k]]; xm <- a+tw+g/2; y1 <- ytop-th-g/2; r <- a+3*tw+2*g; yb <- ytop-3*th-2*g
  F3 <- F3+annotate("segment",x=xm,xend=xm,y=ytop+.6,yend=y1,linetype="22",colour=brick,linewidth=.55)+annotate("segment",x=a-.6,xend=xm,y=y1,yend=y1,linetype="22",colour=brick,linewidth=.55)+
    annotate("rect",xmin=xm,xmax=r+.4,ymin=yb-.4,ymax=y1,fill=NA,colour="black",linewidth=.9)+
    tx(a+cx+tw/2,ytop+3.3,c("<7.5%","7.5 to <15%","\u226515%","All"),8)+tx(a+(3*tw+2*g)/2,ytop+8.2,"PREVENT 10-year risk of total CVD",8)+
    tx(a-.2,ytop+14,c(CVD="Death from cardiovascular causes",`Non-CVD`="Death from other causes")[[k]],9,0,"bold") }
F3 <- F3+tx(23.5,ytop-ry-th/2,c("No limitation","Some\ndifficulty","Severe\ndifficulty","Any\nlimitation"),8,1)+tx(c(x0[[1]]-6,x0[[2]]-6),ytop+14.1,c("A","B"),11,0,"bold")
# shared colour bar
bx <- 62; bw <- 54; pos <- function(v) bx+bw*(tr(v)-tr(1))/(tr(up)-tr(1))
F3 <- F3+annotation_raster(bar(cream,brick),bx,bx+bw,5.6,8.2,interpolate=TRUE)+annotate("segment",x=pos(c(2,5,10,20,30)),xend=pos(c(2,5,10,20,30)),y=5.6,yend=8.2,colour="white",linewidth=.25)+
  tx(pos(c(2,5,10,20,30)),3.3,c("2%","5%","10%","20%","30%"),8)+tx(bx+bw/2,10.9,"10-year mortality",8)
F3 <- F3+canvas(W,H); save(F3,"Figure 3",W,H)
# Figure 4, subgroups and sensitivity analyses, overall result last
A <- fread("results/models.csv")[outcome%in%c("cvd","ncv")&term=="mob"]; I <- fread("results/imputation.csv")
I[, analysis := paste0(model,", multiple imputation")]; i2 <- merge(I[,.(analysis,outcome,hr,lo,hi)], A[analysis=="Primary model",.(outcome,n,events)], by="outcome"); i2[, se := (log(hi)-log(lo))/(2*1.98)]
A <- rbind(A[,.(analysis,outcome,n,events,hr,lo,hi,se)], i2[,.(analysis,outcome,n,events,hr,lo,hi,se)])
rows <- list(`Adjustment`=c("Age and sex only, all eligible adults"="Age and sex, all eligible adults","Age and sex only"="Age and sex, without PREVENT","Body mass index added"="Primary model and BMI","Primary model, Model 2 participants"="Primary model, Model 2 sample","Model 2"="Model 2","Model 2, multiple imputation"="Model 2, imputed covariates","Primary model, Model 3 participants"="Primary model, Model 3 sample","Model 2, Model 3 participants"="Model 2, Model 3 sample","Model 3"="Model 3","Model 3, multiple imputation"="Model 3, imputed covariates"),
 `Subgroup`=c("Men"="Men","Women"="Women","Age 60 to 69"="Age 60 to 69 years","Age 70 to 79"="Age 70 to 79 years","Never smokers"="Never smoked","Former or current smokers"="Former or current smoking"),
 `Excluded from the analysis`=c("First 2 years of follow-up excluded"="First 2 years of follow-up","First 5 years of follow-up excluded"="First 5 years of follow-up","Arthritis excluded"="Arthritis","Limitation from musculoskeletal conditions only excluded"="Musculoskeletal causes only","Cancer history excluded"="Cancer","Chronic lung disease excluded"="Chronic lung disease","Hospital stay in past year excluded"="Hospital stay in past year","Cancer, lung disease or hospital stay excluded"="All three illness groups","Statin users excluded"="Statin use","2011 to 2014 excluded"="2011 to 2014 cycles"),
 `Reference risk or time scale`=c("PREVENT ASCVD as anchor"="PREVENT risk of ASCVD","PREVENT heart failure as anchor"="PREVENT risk of heart failure","Inputs outside PREVENT ranges set to the limit"="Inputs set to PREVENT limits","Age as the time scale"="Age as the time scale"))
rh <- 4.75; W <- 178; nr <- sum(lengths(rows))+length(rows); H <- 15+nr*rh+1.5+7+12
L <- list(); yy <- H-15; heads <- list()
for (h in names(rows)) { heads[[h]] <- yy-rh/2; yy <- yy-rh; for (k in names(rows[[h]])) { L[[length(L)+1]] <- data.table(analysis=k,lab=rows[[h]][[k]],y=yy-rh/2); yy <- yy-rh } }
yo <- yy-1.5-3.5; L <- rbindlist(L); P <- merge(L,A,by="analysis"); stopifnot(nrow(P)==2*nrow(L)); O <- A[analysis=="Primary model"]
px <- list(cvd=c(67.5,90),ncv=c(130.5,153)); dx <- c(cvd=64.5,ncv=127.5); hx <- c(cvd=115,ncv=177.8); lim <- log(c(.78,3.7)); fx <- function(o,v) mapply(function(a,b) px[[a]][1]+(log(b)-lim[1])/diff(lim)*diff(px[[a]]),o,v)
P[, `:=`(xe=fx(outcome,hr),xa=fx(outcome,lo),xb=fx(outcome,hi))][, s := sqrt((1/se^2)/max(1/se^2)),by=outcome][, s := 1.05+1.0*s]
O[, `:=`(xe=fx(outcome,hr),xa=fx(outcome,lo),xb=fx(outcome,hi))]
tb <- H-15; F4 <- ggplot()+annotate("rect",xmin=0,xmax=W,ymin=yo-3.3,ymax=yo+3.3,fill="#FBECE5")+annotate("segment",x=0,xend=W,y=yo+3.5,yend=yo+3.5,colour=ink,linewidth=.45)
for (o in c("cvd","ncv")) { z <- fx(o,1); e <- O[outcome==o]
  F4 <- F4+annotate("segment",x=z,xend=z,y=tb,yend=yo-3.6,linetype="22",colour=grey,linewidth=.4)+annotate("segment",x=e$xe,xend=e$xe,y=tb,yend=yo,colour=brick,linewidth=.3,alpha=.55)+
   annotate("segment",x=px[[o]][1],xend=px[[o]][2],y=yo-3.8,yend=yo-3.8,colour=ink,linewidth=.35)+annotate("segment",x=fx(o,c(1,2,3)),xend=fx(o,c(1,2,3)),y=yo-3.8,yend=yo-4.7,colour=ink,linewidth=.35)+tx(fx(o,c(1,2,3)),yo-6.5,c("1","2","3"),8)+tx(mean(px[[o]]),yo-10.2,"Hazard ratio",8) }
F4 <- F4+geom_segment(data=P,aes(x=xa,xend=xb,y=y,yend=y),colour=navy,linewidth=.45)+geom_tile(data=P,aes(xe,y,width=s,height=s),fill=navy)+
  geom_text(data=P,aes(hx[outcome],y,label=sprintf("%.2f (%.2f to %.2f)",hr,lo,hi)),hjust=1,size=pt(8),family=fam,colour=ink)+geom_text(data=P,aes(dx[outcome],y,label=fm(events)),hjust=1,size=pt(8),family=fam,colour=ink)+
  geom_text(data=P[outcome=="cvd"],aes(52.5,y,label=fm(n)),hjust=1,size=pt(8),family=fam,colour=ink)+tx(2.5,L$y,L$lab,8,0)+tx(.5,unlist(heads),names(heads),8,0,"bold")+
  geom_segment(data=O,aes(x=xa,xend=xb,y=yo,yend=yo),colour=brick,linewidth=.9)+geom_tile(data=O,aes(xe,yo,width=3.3,height=3.3),fill=brick)+
  tx(hx[O$outcome],yo,sprintf("%.2f (%.2f to %.2f)",O$hr,O$lo,O$hi),8.5,1,"bold",brick)+tx(dx[O$outcome],yo,fm(O$events),8.5,1,"bold",brick)+tx(52.5,yo,fm(O$n[1]),8.5,1,"bold",brick)+tx(1,yo,"Overall, primary model",8.5,0,"bold",brick)+
  tx(c(52.5,64.5,115,127.5,177.8),H-11.6,c("n","Deaths","HR (95% CI)","Deaths","HR (95% CI)"),8,1)+tx(c(56,119),H-3.5,c("A","B"),11,0,"bold")+tx(c(60.5,123.5),H-3.6,c("Cardiovascular death","Noncardiovascular death"),9,0,"bold")+canvas(W,H)
save(F4,"Figure 4",W,H)
