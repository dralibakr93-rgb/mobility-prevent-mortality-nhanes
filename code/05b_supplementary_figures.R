# Supplementary Figures S1 to S3, drawn from the saved results
source("code/05_figure_setup.R")
# Supplementary Figure S1, missing values by survey cycle
M <- fread("results/missing_by_cycle.csv"); cy <- setdiff(unique(M$cycle),"All"); cy <- sort(cy)
o1 <- c("eGFR","Total cholesterol","HDL cholesterol","Systolic blood pressure","Body mass index","Mobility","Antihypertensive use","Current smoking","Diabetes","Statin use","At least 1 PREVENT input"); o2 <- c("Family income","Depressive symptoms","Chronic lung disease","Arthritis","Cancer history","Education","Smoking history")
nm <- c(eGFR="Estimated GFR",`Antihypertensive use`="Blood pressure medication",Mobility="Mobility questions",`Depressive symptoms`="Depressive symptoms (PHQ-9)")
M[, pc := 100*miss/N][, lab := fcase(is.na(miss),"NA",miss==0,"0",pc<.05,"<0.1",pc>=.05,sprintf("%.1f",pc))]
W <- 178; rh <- 5.7; tw <- 12.2; g <- .7; lx <- 45; hd <- 6.6; H <- 18+2*hd+18*rh+2.5+14
yh1 <- H-18; y1 <- yh1-hd; yh2 <- y1-11*rh-2.5; y2 <- yh2-hd
yr <- c(setNames(y1-(seq_along(o1)-1)*rh,o1),setNames(y2-(seq_along(o2)-1)*rh,o2)); cxs <- setNames(lx+(0:7)*(tw+g),cy); cxs["All"] <- lx+8*(tw+g)+1.8
M[, `:=`(xl=cxs[cycle],yt=yr[var])][, tot := var=="At least 1 PREVENT input"]
S1 <- ggplot(M)+geom_rect(data=M[!is.na(pc)],aes(xmin=xl,xmax=xl+tw,ymin=yt-rh+g,ymax=yt,fill=pc))+geom_rect(data=M[is.na(pc)],aes(xmin=xl+.12,xmax=xl+tw-.12,ymin=yt-rh+g+.12,ymax=yt-.12),fill="white",colour="#C9C8C4",linewidth=.3)+
  geom_text(aes(xl+tw/2,yt-(rh-g)/2,label=lab,colour=!is.na(pc)&pc>=99,fontface=ifelse(tot|cycle=="All","bold","plain")),size=pt(8),family=fam)+scale_colour_manual(values=c(`FALSE`=ink,`TRUE`="white"),guide="none")+scale_fill_gradient(low="#F4F3F0",high="#86A3C8",limits=c(0,14),guide="none")
for (v in names(yr)) S1 <- S1+tx(lx-2,yr[[v]]-(rh-g)/2,if (v%in%names(nm)) nm[[v]] else v,8,1,if (v=="At least 1 PREVENT input") "bold" else "plain")
T <- M[cycle=="All"]; S1 <- S1+tx(rep(177,nrow(T)),T$yt-(rh-g)/2,sprintf("%s/%s",fm(T$miss),fm(T$N)),8,1,ifelse(T$tot,"bold","plain"))
ya <- yr[["At least 1 PREVENT input"]]; S1 <- S1+annotate("rect",xmin=lx-.5,xmax=cxs[["All"]]+tw+.5,ymin=ya-rh+g-.45,ymax=ya+.45,fill=NA,colour="black",linewidth=.7)+
  tx(.5,c(yh1,yh2)-hd/2+.3,c("Adults without cardiovascular disease: PREVENT inputs and mobility","Analyzed participants: covariates"),8.5,0,"bold")+
  tx(cxs[c(cy,"All")]+tw/2,H-13,c(sub("-","\nto ",cy),"All\ncycles"),8,.5,c(rep("plain",8),"bold"))+tx(177,H-13,"Missing/n",8,1,"bold")+tx(lx+(8*tw+7*g)/2,H-4.5,"NHANES cycle",8.5)
xs <- cxs[["All"]]-1.25; S1 <- S1+annotate("segment",x=xs,xend=xs,y=H-9,yend=y2-7*rh+g,colour=grey,linewidth=.35)
bx <- lx+20; bw <- 60; S1 <- S1+annotation_raster(bar("#F4F3F0","#86A3C8"),bx,bx+bw,5.4,7.8,interpolate=TRUE)+tx(bx+bw*c(0,2,4,6,8,10,12,14)/14,3.2,c("0","2","4","6","8","10","12","14"),8)+tx(bx-2,6.6,"Missing, %",8,1)+canvas(W,H)
save(S1,"Supplementary Figure S1",W,H)

# Supplementary Figure S2, subgroups and sensitivity analyses, overall result last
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
tb <- H-15; S3 <- ggplot()+annotate("rect",xmin=0,xmax=W,ymin=yo-3.3,ymax=yo+3.3,fill="#FBECE5")+annotate("segment",x=0,xend=W,y=yo+3.5,yend=yo+3.5,colour=ink,linewidth=.45)
for (o in c("cvd","ncv")) { z <- fx(o,1); e <- O[outcome==o]
  S3 <- S3+annotate("segment",x=z,xend=z,y=tb,yend=yo-3.6,linetype="22",colour=grey,linewidth=.4)+annotate("segment",x=e$xe,xend=e$xe,y=tb,yend=yo,colour=brick,linewidth=.3,alpha=.55)+
   annotate("segment",x=px[[o]][1],xend=px[[o]][2],y=yo-3.8,yend=yo-3.8,colour=ink,linewidth=.35)+annotate("segment",x=fx(o,c(1,2,3)),xend=fx(o,c(1,2,3)),y=yo-3.8,yend=yo-4.7,colour=ink,linewidth=.35)+tx(fx(o,c(1,2,3)),yo-6.5,c("1","2","3"),8)+tx(mean(px[[o]]),yo-10.2,"Hazard ratio",8) }
S3 <- S3+geom_segment(data=P,aes(x=xa,xend=xb,y=y,yend=y),colour=navy,linewidth=.45)+geom_tile(data=P,aes(xe,y,width=s,height=s),fill=navy)+
  geom_text(data=P,aes(hx[outcome],y,label=sprintf("%.2f (%.2f to %.2f)",hr,lo,hi)),hjust=1,size=pt(8),family=fam,colour=ink)+geom_text(data=P,aes(dx[outcome],y,label=fm(events)),hjust=1,size=pt(8),family=fam,colour=ink)+
  geom_text(data=P[outcome=="cvd"],aes(52.5,y,label=fm(n)),hjust=1,size=pt(8),family=fam,colour=ink)+tx(2.5,L$y,L$lab,8,0)+tx(.5,unlist(heads),names(heads),8,0,"bold")+
  geom_segment(data=O,aes(x=xa,xend=xb,y=yo,yend=yo),colour=brick,linewidth=.9)+geom_tile(data=O,aes(xe,yo,width=3.3,height=3.3),fill=brick)+
  tx(hx[O$outcome],yo,sprintf("%.2f (%.2f to %.2f)",O$hr,O$lo,O$hi),8.5,1,"bold",brick)+tx(dx[O$outcome],yo,fm(O$events),8.5,1,"bold",brick)+tx(52.5,yo,fm(O$n[1]),8.5,1,"bold",brick)+tx(1,yo,"Overall, primary model",8.5,0,"bold",brick)+
  tx(c(52.5,64.5,115,127.5,177.8),H-11.6,c("n","Deaths","HR (95% CI)","Deaths","HR (95% CI)"),8,1)+tx(c(56,119),H-3.5,c("A","B"),11,0,"bold")+tx(c(60.5,123.5),H-3.6,c("Cardiovascular death","Noncardiovascular death"),9,0,"bold")+canvas(W,H)
save(S3,"Supplementary Figure S2",W,H)

# Supplementary Figure S3, PREVENT-equivalent risk
eq <- fread("results/equivalent.csv"); E <- ggplot(eq,aes(100*p,100*est))+geom_ribbon(aes(ymin=100*lo,ymax=100*hi),fill="#D3DCE8")+geom_abline(slope=1,intercept=0,linetype="dashed",linewidth=.4,colour=grey)+geom_line(colour=navy,linewidth=.8)+annotate("text",x=20.3,y=17,label="Same risk",colour=dk,size=pt(8.5),family=fam,hjust=0)+
 scale_x_continuous(breaks=c(5,7.5,10,15,20,25),labels=c("5","7.5","10","15","20","25"),limits=c(3,25),expand=c(0,0))+scale_y_continuous(breaks=seq(0,40,10),limits=c(0,40),expand=c(0,0))+labs(x="PREVENT 10-year risk of total CVD with mobility limitation, %",y="PREVENT risk without limitation at the\nsame cardiovascular mortality, %")+
 theme_classic(base_size=9,base_family=fam)+theme(axis.line=element_line(linewidth=.35,colour=ink),axis.ticks=element_line(linewidth=.35,colour=ink),axis.text=element_text(size=8,colour=ink),axis.title=element_text(size=8.5,colour=ink),plot.margin=margin(4,12,4,4))
save(E,"Supplementary Figure S3",120,90)
