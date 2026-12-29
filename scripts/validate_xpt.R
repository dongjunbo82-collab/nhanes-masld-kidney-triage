library(foreign)
dat=read.csv("data/processed/masld_kidney.csv")
for(early in c(TRUE,FALSE)){
 x=dat[startsWith(dat$period,"2017")==early,]
 rd=function(n)read.xport(if(early)paste0("data/raw_2017_2020/P_",n,".xpt") else paste0("data/raw/",n,"_L.xpt"))
 for(n in c("DEMO","ALQ","LUX","BMX","BPXO","BPQ","DIQ","GHB","HDL","BIOPRO","CBC","ALB_CR","HEPBD","HEPC","MCQ")){
  f=rd(n);stopifnot(!anyDuplicated(f$SEQN));z=match(x$SEQN,f$SEQN)
  stopifnot(all(f$SEQN %in% x$SEQN))
  for(k in setdiff(intersect(names(x),names(f)),c("SEQN",if(n!="BIOPRO") "WTPH2YR")))stopifnot(isTRUE(all.equal(x[[k]],f[[k]][z],tolerance=1e-12,check.attributes=FALSE)))
 }
 yes=function(x) !is.na(x)&x
 with(x,{
 female=RIAGENDR==2;asian=RIDRETH3==6
 sb=rowMeans(cbind(BPXOSY1,BPXOSY2,BPXOSY3),na.rm=TRUE);db=rowMeans(cbind(BPXODI1,BPXODI2,BPXODI3),na.rm=TRUE)
 metabolic=yes(BMXBMI>=ifelse(asian,23,25)|BMXWAIST>=ifelse(female,80,ifelse(asian,90,94))|DIQ010%in%c(1,3)|LBXGH>=5.7|sb>=130|db>=85|BPQ020==1|LBXSTR>=150|LBDHDD<=ifelse(female,50,40))
 freq=c(0,365,300,182,104,52,30,12,9,4.5,1.5)[ALQ121+1]
 alc=ifelse(ALQ111%in%2 | ALQ121%in%0,0,ifelse(ALQ130<=30,14*freq*ALQ130/365,NA))
 eligible=yes(RIDAGEYR>=20 & analysis_weight>0 & LUAXSTAT==1 & LUANMVGP>=10 & LUXSIQRM<30 & !is.na(LUXSMED)&LUXCAPM>=248 & metabolic & alc<ifelse(female,20,30) & LBDHBG==2 & !(LBXHCR%in%1) & (LBDHCI==2 | LBXHCR%in%c(2,3)))
 cr=LBXSCR/ifelse(female,.7,.9)
 eg=142*pmin(cr,1)^ifelse(female,-.241,-.302)*pmax(cr,1)^-1.2*.9938^RIDAGEYR*ifelse(female,1.012,1)
 kid=as.numeric(eg<60|URDACT>=30)
 F4=RIDAGEYR*LBXSASSI/(LBXPLTSI*sqrt(LBXSATSI))
 S=2.97*RIDAGEYR+5.99*pmin(BMXBMI,40)+62.85*yes(DIQ010==1|LBXGH>=6.5)+154.85*log(LBXSASSI)-58.23*log(LBXSATSI)+195.48*log(LBXSTP-LBXSAL)-141.61*log(LBXPLTSI)-75
 stopifnot(all(eligible==base_masld),isTRUE(all.equal(kid,kidney_abnormal)),isTRUE(all.equal(F4[eligible],fib4[eligible])),isTRUE(all.equal(S[eligible],safe[eligible])))
 print(c(early=early,eligible=sum(eligible),kidney=sum(eligible&kid==1,na.rm=T)))
 })
}
cat("PASS: source fields, eligibility, kidney classification, FIB-4 and SAFE\n")
