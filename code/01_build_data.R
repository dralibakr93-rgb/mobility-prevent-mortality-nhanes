# Cohort: NHANES 2003 to 2018, base PREVENT risks, reported mobility and the 2019 linked mortality files
# Raw .xpt files and mortality .dat files go in data/raw (see README.md)
suppressPackageStartupMessages({library(haven);library(data.table)})
raw<-"data/raw"
cyc<-data.table(y=seq(1999,2017,2),s=c("","_B","_C","_D","_E","_F","_G","_H","_I","_J"))
rd<-function(n){x<-as.data.table(read_xpt(file.path(raw,paste0(n,".xpt"))));x[]}
pick<-function(d,...){for(n in c(...))if(n%in%names(d))return(as.numeric(d[[n]]));rep(NA_real_,nrow(d))}
egfrf<-function(scr,age,sex){k<-ifelse(sex==2,.7,.9);a<-ifelse(sex==2,-.241,-.302);142*pmin(scr/k,1)^a*pmax(scr/k,1)^(-1.2)*.9938^age*ifelse(sex==2,1.012,1)}
bpm<-function(x){x<-x[is.finite(x)&x>0];if(length(x)>1)x<-x[-1];if(length(x))mean(x) else NA_real_}
one<-function(y,s){
 lab<-if(y==1999)c("LAB13","LAB18","LAB10") else if(y%in%c(2001,2003))paste0(c("L13","L40","L10"),s) else paste0(c("TCHOL","HDL","BIOPRO","GHB"),s)
 d<-rd(paste0("DEMO",s)); for(n in c(paste0(c("BMX","BPX","BPQ","SMQ","DIQ","MCQ","PFQ","HUQ"),s),lab)){z<-rd(n);z<-z[,c("SEQN",setdiff(names(z),names(d))),with=FALSE];d<-merge(d,z,by="SEQN",all.x=TRUE)}
 rx<-rd(paste0("RXQ_RX",s)); dn<-toupper(trimws(as.character(if("RXDDRUG"%in%names(rx))rx$RXDDRUG else rx$RXD240B)))
 u<-pick(rx,"RXDUSE","RXD030"); r<-data.table(SEQN=rx$SEQN,hit=grepl("STATIN",dn)&!grepl("NYSTATIN|CILASTATIN|PENTOSTATIN",dn),use=u)[,.(statin=as.numeric(any(hit))),by=SEQN]
 d<-merge(d,r,by="SEQN",all.x=TRUE)
 o<-data.table(SEQN=d$SEQN,y=y,age=d$RIDAGEYR,sex=d$RIAGENDR,race=d$RIDRETH1,strat=d$SDMVSTRA,psu=d$SDMVPSU,
  w=if(y<2003)d$WTMEC4YR*2/10 else d$WTMEC2YR/10, bmi=d$BMXBMI,ht=d$BMXHT,
  sbp=apply(as.matrix(d[,intersect(paste0("BPXSY",1:4),names(d)),with=FALSE]),1,bpm),
  tc=pick(d,"LBXTC"),hdl=pick(d,"LBDHDD","LBXHDD","LBDHDL"),scr=pick(d,"LBXSCR","LBDSCR"),statin=d$statin,edu=pick(d,"DMDEDUC2"),pir=pick(d,"INDFMPIR"))
 if(y==1999)o[,scr:=1.013*scr+0.147]; if(y==2005)o[,scr:=0.978*scr-0.016]
 o[,egfr:=egfrf(scr,age,sex)]
 o[,dm:=fcase(d$DIQ010%in%1|d$DIQ050%in%1|pick(d,"DIQ070","DID070")%in%1,1,d$DIQ010%in%c(2,3),0,default=NA)]
 o[,smk:=fcase(d$SMQ020==1&d$SMQ040%in%1:2,1,d$SMQ020==2|(d$SMQ020==1&d$SMQ040==3),0,default=NA)]
 a50<-pick(d,"BPQ050A");o[,bptx:=fcase(a50%in%1,1,a50%in%2|(is.na(a50)&(d$BPQ020%in%2|pick(d,"BPQ040A")%in%2)),0,default=NA)]
 cv<-sapply(c("B","C","D","E","F"),function(k)pick(d,paste0("MCQ160",k),paste0("MCQ160",tolower(k))));o[,cvd_no:=rowSums(cv==2,na.rm=TRUE)==5]
 p<-function(k)pick(d,paste0("PFQ061",k),paste0("PFQ060",k)); eq<-pick(d,"PFQ054","PFQ055")
 lim<-function(v)v%in%2:4
 b<-p("B");c<-p("C");o[,mob:=fcase(eq%in%1|lim(b)|lim(c),1,eq%in%2&b%in%1&c%in%1,0,default=NA)]
 A<-sapply(c("H","J","K","L"),p);I<-sapply(c("A","F","G"),p)
 o[,adl:=fcase(rowSums(A>=2&A<=4,na.rm=TRUE)>0,1,rowSums(A==1,na.rm=TRUE)==4,0,default=NA)]
 o[,iadl:=fcase(rowSums(I>=2&I<=4,na.rm=TRUE)>0,1,rowSums(I==1,na.rm=TRUE)==3,0,default=NA)]
 o[,cancer:=pick(d,"MCQ220")];o[,hosp:=pick(d,"HUQ070","HUD070","HUQ071")]
 L<-readLines(file.path(raw,sprintf("NHANES_%d_%d_MORT_2019_PUBLIC.dat",y,y+1)));nf<-function(i,j)suppressWarnings(as.numeric(trimws(substr(L,i,j))))
 m<-data.table(SEQN=nf(1,6),elig=nf(15,15),death=nf(16,16),cause=nf(17,19),mo=nf(46,48))
 merge(o,m,by="SEQN",all.x=TRUE)}
D<-rbindlist(lapply(3:10,function(i)one(cyc$y[i],cyc$s[i])),fill=TRUE)
co<-read.csv("data/prevent_base_coefficients.csv")
T<-with(D,{a<-(age-55)/10;n<-(tc-hdl)*.02586-3.5;h<-(hdl*.02586-1.3)/.3;s1<-(pmin(sbp,110)-110)/20;s2<-(pmax(sbp,110)-130)/20;b1<-(pmin(bmi,30)-25)/5;b2<-(pmax(bmi,30)-30)/5;e1<-(pmin(egfr,60)-60)/-15;e2<-(pmax(egfr,60)-90)/-15;cbind(a,n,h,s1,s2,dm,smk,b1,b2,e1,e2,bptx,statin,bptx*s2,statin*n,a*n,a*h,a*s2,a*dm,a*smk,a*b2,a*e1,1)})
sc<-function(k){r<-rep(NA_real_,nrow(D));for(x in 1:2){i<-which(D$sex==x);r[i]<-plogis(T[i,]%*%co[[paste0(c("male_","female_")[x],k)]])};r}
for(k in c("total_cvd","ascvd","heart_failure"))if(paste0("male_",k)%in%names(co))D[[k]]<-sc(k)
# conditions, causes of difficulty, depressive symptoms and grip strength
cy<-data.table(y=seq(2003,2017,2),s=c("_C","_D","_E","_F","_G","_H","_I","_J"))
pick<-function(d,n)if(n%in%names(d))as.numeric(d[[n]]) else rep(NA_real_,nrow(d))
yn<-function(x)fcase(x%in%1,1,x%in%2,0,default=NA_real_)
X<-rbindlist(lapply(1:8,function(i){s<-cy$s[i];r<-function(n)as.data.table(read_xpt(file.path(raw,paste0(n,s,".xpt"))))
 m<-r("MCQ");p<-r("PFQ");k<-r("SMQ")
 o<-merge(m[,.(SEQN,arth=yn(pick(m,"MCQ160A")),emph=yn(pick(m,"MCQ160G")),cbr=yn(pick(m,"MCQ160K")),copd=yn(pick(m,"MCQ160O")),ca=yn(pick(m,"MCQ220")))],
  p[,.(SEQN,eq=pick(p,"PFQ054"),wk=pick(p,"PFQ061B"),st=pick(p,"PFQ061C"),h1=pick(p,"PFQ063A"),h2=pick(p,"PFQ063B"),h3=pick(p,"PFQ063C"),h4=pick(p,"PFQ063D"),h5=pick(p,"PFQ063E"))],by="SEQN",all=TRUE)
 o<-merge(o,k[,.(SEQN,smkh=fcase(SMQ020==2,"Never",SMQ020==1&SMQ040==3,"Former",SMQ020==1&SMQ040%in%1:2,"Current",default=NA_character_))],by="SEQN",all=TRUE)
 if(s!="_C"){q<-r("DPQ");v<-as.matrix(q[,paste0("DPQ0",1:9,"0"),with=F]);v[v>3]<-NA;q[,phq:=rowSums(v)];o<-merge(o,q[,.(SEQN,phq)],by="SEQN",all=TRUE)}
 if(s%in%c("_G","_H")){g<-r("MGX");o<-merge(o,g[,.(SEQN,grip=MGDCGSZ)],by="SEQN",all=TRUE)}
 o}),fill=TRUE)
D<-merge(D,X,by="SEQN",all.x=TRUE)
D[,copdx:=fcase(emph%in%1|cbr%in%1|copd%in%1,1,emph%in%0&cbr%in%0,0,default=NA)]
D[,inc:=age>=60&age<=79&cvd_no&!is.na(w)&w>0]
D[,rng:=tc>=130&tc<=320&hdl>=20&hdl<=100&sbp>=90&sbp<=200&egfr>=15&egfr<=140&bmi>=18.5&bmi<=39.9]
inp<-c("tc","hdl","sbp","egfr","bmi","dm","smk","bptx")
D[,statin1:=fifelse(is.na(statin),0,statin)]
D[,cc:=complete.cases(D[,inp,with=FALSE])&!is.na(statin)]
D[,ok:=inc&cc&rng%in%TRUE&elig%in%1&!is.na(mo)&!is.na(mob)&!is.na(ht)]
D[,lev:=fcase(mob==0,"None",eq%in%1|wk%in%3:4|st%in%3:4,"Much",wk%in%2|st%in%2,"Some",default=NA_character_)]
D[,item:=fcase(mob==0,"None",eq%in%1,"Equip",wk%in%2:4&st%in%2:4,"Both",wk%in%2:4,"Walk",st%in%2:4,"Stairs")]
# PREVENT total CVD risk with inputs outside the ranges set to the limit
cl<-function(x,a,b)pmin(pmax(x,a),b)
E<-copy(D)[,`:=`(tc=cl(tc,130,320),hdl=cl(hdl,20,100),sbp=cl(sbp,90,200),egfr=cl(egfr,15,140),bmi=cl(bmi,18.5,39.9))]
f<-function(D,k){T<-with(D,{a<-(age-55)/10;n<-(tc-hdl)*.02586-3.5;h<-(hdl*.02586-1.3)/.3;s1<-(pmin(sbp,110)-110)/20;s2<-(pmax(sbp,110)-130)/20;b1<-(pmin(bmi,30)-25)/5;b2<-(pmax(bmi,30)-30)/5;e1<-(pmin(egfr,60)-60)/-15;e2<-(pmax(egfr,60)-90)/-15;cbind(a,n,h,s1,s2,dm,smk,b1,b2,e1,e2,bptx,statin,bptx*s2,statin*n,a*n,a*h,a*s2,a*dm,a*smk,a*b2,a*e1,1)})
r<-rep(NA_real_,nrow(D));for(x in 1:2){i<-which(D$sex==x);r[i]<-plogis(T[i,]%*%co[[paste0(c("male_","female_")[x],k)]])};r}
stopifnot(max(abs(f(D,"total_cvd")-D$total_cvd),na.rm=TRUE)<1e-12); D[,lpw:=qlogis(f(E,"total_cvd"))]; saveRDS(D,"data/cohort.rds")
