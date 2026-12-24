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

# Supplementary Figure S2, PREVENT-equivalent risk
eq <- fread("results/equivalent.csv"); E <- ggplot(eq,aes(100*p,100*est))+geom_ribbon(aes(ymin=100*lo,ymax=100*hi),fill="#D3DCE8")+geom_abline(slope=1,intercept=0,linetype="dashed",linewidth=.4,colour=grey)+geom_line(colour=navy,linewidth=.8)+annotate("text",x=20.3,y=17,label="Same risk",colour=dk,size=pt(8.5),family=fam,hjust=0)+
 scale_x_continuous(breaks=c(5,7.5,10,15,20,25),labels=c("5","7.5","10","15","20","25"),limits=c(3,25),expand=c(0,0))+scale_y_continuous(breaks=seq(0,40,10),limits=c(0,40),expand=c(0,0))+labs(x="PREVENT 10-year risk of total CVD with mobility limitation, %",y="PREVENT risk without limitation at the\nsame cardiovascular mortality, %")+
 theme_classic(base_size=9,base_family=fam)+theme(axis.line=element_line(linewidth=.35,colour=ink),axis.ticks=element_line(linewidth=.35,colour=ink),axis.text=element_text(size=8,colour=ink),axis.title=element_text(size=8.5,colour=ink),plot.margin=margin(4,12,4,4))
save(E,"Supplementary Figure S2",120,90)
