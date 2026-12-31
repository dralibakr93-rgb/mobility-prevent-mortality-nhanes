# Supplementary Figures S1 and S2, drawn from the saved results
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

# Supplementary Figure S2, overlap of the two groups by sex, age and PREVENT risk
A <- readRDS("results/setup.rds")$D[ok==TRUE]; ab <- c("60 to 64","65 to 69","70 to 74","75 to 79"); rb <- c("<7.5%","7.5 to <15%","15 to <25%","\u226525%")
A[, `:=`(ag=cut(age,c(60,65,70,75,80),right=FALSE,labels=ab),rk=cut(100*total_cvd,c(0,7.5,15,25,100),right=FALSE,labels=rb))]
O <- merge(CJ(sex=1:2,ag=ab,rk=rb,sorted=FALSE),A[,.(n=.N,k=sum(mob),p=100*weighted.mean(mob,wt)),by=.(sex,ag=as.character(ag),rk=as.character(rk))],by=c("sex","ag","rk"),all.x=TRUE); O[is.na(n), `:=`(n=0L,k=0L)]; fwrite(O,"results/overlap_cells.csv"); stopifnot(sum(O$n)==nrow(A),sum(O$k)==sum(A$mob))
W <- 160; tw <- 15.6; th <- 12; g <- 1; x0 <- c(20,92); H <- 84; yt <- 66; O[, `:=`(xl=x0[sex]+(match(rk,rb)-1)*(tw+g),yy=yt-(match(ag,ab)-1)*(th+g),few=n<30)]; O[, dark := !few&p>=45]
S2 <- ggplot(O)+geom_rect(data=O[few==FALSE],aes(xmin=xl,xmax=xl+tw,ymin=yy-th,ymax=yy,fill=p))+geom_rect(data=O[few==TRUE],aes(xmin=xl+.15,xmax=xl+tw-.15,ymin=yy-th+.15,ymax=yy-.15),fill="white",colour="#C9C8C4",linewidth=.35)+
  geom_text(data=O[few==FALSE],aes(xl+tw/2,yy-4.4,label=sprintf("%.0f%%",p),colour=dark),size=pt(10.5),fontface="bold",family=fam)+geom_text(data=O[few==FALSE],aes(xl+tw/2,yy-8.9,label=paste0(k,"/",fm(n)),colour=dark),size=pt(8),family=fam)+geom_text(data=O[few==TRUE],aes(xl+tw/2,yy-th/2,label=ifelse(n==0,"None",paste0(k,"/",fm(n)))),size=pt(8),family=fam,colour=dk)+
  scale_colour_manual(values=c(`FALSE`=ink,`TRUE`="white"),guide="none")+scale_fill_gradient(low="#EEF2F7",high=navy,limits=c(5,72),guide="none")
for (j in 1:2) S2 <- S2+tx(x0[j]-6,yt+14.1,c("A","B")[j],11,0,"bold")+tx(x0[j]-.2,yt+14,c("Men","Women")[j],9,0,"bold")+tx(x0[j]+(4*tw+3*g)/2,yt+8.4,"PREVENT 10-year risk of total CVD",8)+tx(x0[j]+(0:3)*(tw+g)+tw/2,yt+3.4,rb,8)
S2 <- S2+tx(x0[1]-1.6,yt-(0:3)*(th+g)-th/2,ab,8,1)+tx(x0[1]-1.6,yt+3.4,"Age, years",8,1)
bx <- 55; bw <- 50; S2 <- S2+annotation_raster(bar("#EEF2F7",navy),bx,bx+bw,5.2,7.6,interpolate=TRUE)+tx(bx+bw*(c(10,30,50,70)-5)/67,3,c("10","30","50","70"),8)+tx(bx-2,6.4,"Mobility limitation, %",8,1)+canvas(W,H)
save(S2,"Supplementary Figure S2",W,H)
