# S26 and S28: conditional sensitivity scenarios and bounded interval checks
bounded=function(s,v){
 if(length(unique(v))<2)return('NE')
 s$variables$positive=as.numeric(v)
 fit=svyciprop(~positive,s,method='logit',df=degf(s))
 sprintf('%.1f (%.1f to %.1f)',1000*coef(fit),1000*confint(fit)[1],1000*confint(fit)[2])
}
for(i in 1:2){
 z=designs[[i]]
 for(mode in c('Primary','Expanded','Scores','Joint','CAP 274','Age >65')){
  u=z
  x=u$variables
  if(mode %in% c('Scores','Joint')){
   plus=5*(x$RIDAGEYR==80)
   x$fib4=x$fib4*(x$RIDAGEYR+plus)/pmax(1,x$RIDAGEYR)
   x$safe=x$safe+2.97*plus
   if(mode=='Joint'){
    eg=x$egfr_2021*0.9938^plus
    x$kidney_abnormal=ifelse(eg<60|x$URDACT>=30,1,ifelse(!is.na(eg)&!is.na(x$URDACT),0,NA))
   }
  }
  x$fix=as.numeric(x$fib4>=1.3)
  x$adapt=as.numeric(x$fib4>=ifelse(x$RIDAGEYR>=if(mode=='Age >65')66 else 65,2,1.3))
  u$variables=x
  g=if(mode=='Expanded')subset(u,vcte_reliable==1 & LUXCAPM>=248 & cmrf_any==1 & (is.na(masld_alcohol)|masld_alcohol==1) & no_active_viral==1) else subset(u,base_masld==1)
  if(mode=='CAP 274')g=subset(g,LUXCAPM>=274)
  kg=subset(g,kidney_abnormal==1)
  g=subset(g,!is.na(fib4)&!is.na(kidney_abnormal))
  k=subset(g,kidney_abnormal==1);b=subset(k,!is.na(safe));old=subset(k,RIDAGEYR>=65)
  x=b$variables
  idx=x$fix>x$adapt
  y=x$lsm_ge8;high=as.numeric(x$safe>=100)
  seqdiff=idx*(high-1)
  addrow('bandcheck',mode,nrow(x),sum(idx),sum(idx*high),paste(sum(idx*high*y),sum(idx*y),sep='/'),stat(b,seqdiff,1000,FALSE),stat(b,seqdiff*y,1000,FALSE))
  if(mode=='Primary'){
   for(t in c(8,10,12)){
    event=x$LUXSMED>=t
    addrow('sparse',t,sum(idx*event),sum(idx*event*(1-high)),bounded(old,(old$variables$fix-old$variables$adapt)*(old$variables$LUXSMED>=t)),bounded(k,(k$variables$fix-k$variables$adapt)*(k$variables$LUXSMED>=t)),bounded(b,-seqdiff*event),bounded(b,idx*high*event))
   }
  }
  if(mode %in% c('Primary','Expanded')){
    x=g$variables; a=x$RIDAGEYR>=65; K=x$kidney_abnormal; w=x$analysis_weight/sum(x$analysis_weight); Y=1000*(x$fix-x$adapt)*x$lsm_ge8
    L=V=0
    for(j in 0:1){
     q=K==j & a; mu=weighted.mean(Y[q],w[q]); L=L+(2*j-1)*(a*mu+sum(w[a])*q*(Y-mu)/sum(w[q]))
     q=K==j; mu=weighted.mean(Y[q],w[q]);V=V+(2*j-1)*(mu+q*(Y-mu)/sum(w[q]))
    }
    addrow('alcoholstd',mode,sum(K==1),sum(K==0),stat(g,V,1,FALSE),stat(g,L,1,FALSE))
  }
  if(mode %in% c('Primary','Scores','Joint')){
   for(rule in c('Older','Adapted','SAFE 0','SAFE 100','Sequential')){
    s=switch(rule,Older=old,Adapted=k,b)
    x=s$variables
    a=switch(rule,'SAFE 0'=as.numeric(x$safe>=0),'SAFE 100'=as.numeric(x$safe>=100),Sequential=x$adapt+(x$fix-x$adapt)*(x$safe>=100),x$adapt)
    delta=a-x$fix
    addrow('topcode',mode,nrow(kg$variables),rule,nrow(x),sum(x$lsm_ge8),stat(s,delta,1000,FALSE),stat(s,delta*x$lsm_ge8,1000,FALSE))
   }
  }
 }
}
headers$topcode='scenario kidney_n rule n events change_selected change_detected'
headers$bandcheck='scenario paired_n band_n selected_n detected_events change_selected change_detected'
headers$sparse='cutoff events unselected older_loss all_loss sequential_loss sequential_gain'
headers$alcoholstd='scenario kidney_n comparison_n crude standardized'
