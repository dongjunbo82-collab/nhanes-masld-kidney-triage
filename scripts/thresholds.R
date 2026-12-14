# Run from paired.R after the survey designs and helpers exist.
tables <- list()
for(i in 1:2){
 z=update(designs[[i]],fixed=as.numeric(fib4>=1.3),alt=as.numeric(fib4>=ifelse(RIDAGEYR>=65,2,1.3)),low=as.numeric(safe>=0),high=as.numeric(safe>=100))
 z=update(z,seqrule=alt+(fixed-alt)*high)
 k=subset(z,base_masld==1 & kidney_abnormal==1 & !is.na(fib4))
 b=subset(k,!is.na(safe))
 band=subset(b,fixed>alt)
 addrow=function(id,...){tables[[id]]<<-rbind(tables[[id]],c(c('Earlier','Later')[i],...))}
 for(h in c(8,10,12)){
  for(v in c('fixed','alt','low','high')){
   s=if(v %in% c('fixed','alt')) k else b
   x=s$variables;a=x[[v]];y=x$LUXSMED>=h
   addrow('perf',h,v,paste(nrow(x),sum(y),sep='/'),stat(s[y,],a[y],df=degf(s)),stat(s[!y,],1-a[!y],df=degf(s)),stat(s,a),stat(s,a*y,1000),stat(s,(1-a)*y,1000),stat(s[a==0,],y[a==0],df=degf(s)))
  }
  x=b$variables;y=x$LUXSMED>=h
  for(v in c('high','seqrule')) for(ref in c('fixed','alt')){
   diff=x[[v]]-x[[ref]]
   addrow('contrast',h,v,ref,stat(b,diff,1000,FALSE),stat(b,diff*y,1000,FALSE))
  }
 }
 x=b$variables
 for(f in 0:1)for(u in 0:1){
   flag=x$fixed==f & x$high==u
   addrow('cells',paste(f,u,sep='/'),sum(flag),sum(x$lsm_ge8[flag]),stat(b,flag),stat(b,flag*x$lsm_ge8,1000))
 }
 for(j in 1:2){
  s=if(j==1)b else band
  x=s$variables
  for(v in c('fixed','alt','low','high')){
   a=x[[v]];y=x$lsm_ge8
   addrow(paste0('plot',j),v,length(y),sum(a),sum(a*y),stat(s,a,1000),stat(s,a*y,1000),stat(s,(1-a)*y,1000))
  }
 }
 g=subset(z,base_masld==1 & !is.na(kidney_abnormal) & !is.na(fib4) & RIDAGEYR>=65)
 g=update(g,Y=(fixed-alt)*lsm_ge8*1000,A=as.numeric(RIDAGEYR>=75),K=kidney_abnormal)
 x=g$variables
 # Linearized standardized difference with estimated common age weights
 L=rep(0,nrow(x));w=x$analysis_weight/sum(x$analysis_weight)
 for(a in 0:1){
  p=sum(w[x$A==a])
  for(u in 0:1){
   flag=x$K==u & x$A==a
   mu=weighted.mean(x$Y[flag],w[flag])
   L=L+(2*u-1)*((x$A==a)*mu+p*flag*(x$Y-mu)/sum(w[flag]))
  }
 }
 r=svyby(~Y,~K,g,svymean,covmat=TRUE)
 delta=svycontrast(r,c(-1,1))
 ci=coef(delta)+c(-1,1)*qt(.975,degf(g))*SE(delta)[1]
 addrow('older',stat(g[x$K==1,],x$Y[x$K==1],1,FALSE),stat(g[x$K==0,],x$Y[x$K==0],1,FALSE),sprintf('%.1f (%.1f to %.1f)',coef(delta),ci[1],ci[2]),stat(g,L,1,FALSE))
 relaxed=subset(z,vcte_reliable==1 & LUXCAPM>=248 & cmrf_any==1 & (is.na(masld_alcohol)|masld_alcohol==1) & no_active_viral==1 & kidney_abnormal==1 & !is.na(fib4))
 for(scope in c('Primary','Expanded')){
  pool=if(scope=='Primary') k else relaxed
  for(v in c('alt','older','low','high')){
   s=switch(v,older=subset(pool,RIDAGEYR>=65),alt=pool,subset(pool,!is.na(safe)))
   x=s$variables
   diff=x[[if(v=='older')'alt' else v]]-x$fixed
   addrow('alcohol',scope,v,nrow(x),sum(x$lsm_ge8),stat(s,diff,1000,FALSE),stat(s,diff*x$lsm_ge8,1000,FALSE))
  }
 }
}
headers=list(perf='cutoff rule n_events sensitivity specificity assessment detected missed residual',contrast='cutoff rule reference assessments detections',cells='pair n events share detected',older='abnormal comparison crude standardized',alcohol='sample rule n events assessments detections',plot1='rule n selected positive assessments detected missed')
headers$plot2=headers$plot1
source("scripts/scenarios.R")
for(id in names(tables)){
 t=tables[[id]];colnames(t)=c('period',strsplit(headers[[id]],' ')[[1]])
 write.csv(t,file.path(out,if(startsWith(id,'plot'))paste0('Figure_',substr(id,5,5),'_source_data.csv') else paste0('clinical_',id,'.csv')),row.names=FALSE)
}
