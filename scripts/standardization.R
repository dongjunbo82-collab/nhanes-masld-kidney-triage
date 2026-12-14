invisible(Sys.setlocale('LC_ALL','English_United States.utf8'))
src<-readLines('scripts/survey.R',warn=FALSE)
eval(parse(text=src[1:23]))
out<-'outputs/sensitivity'
res<-lapply(names(designs),function(p){
 z<-subset(designs[[p]],base_masld==1 & !is.na(kidney_abnormal))
 prevalence<-coef(svymean(~kidney_abnormal,z))[[1]]
 z<-subset(z,!is.na(fib4) & !is.na(lsm_ge8))
 z<-update(z, a=as.numeric(age65==1), k=as.numeric(kidney_abnormal==1), ka=as.numeric(kidney_abnormal==1 & age65==1), na=as.numeric(kidney_abnormal==0 & age65==1), ky=1000*as.numeric(kidney_abnormal==1 & age65==1 & fib4>=1.3 & fib4<2 & lsm_ge8==1), ny=1000*as.numeric(kidney_abnormal==0 & age65==1 & fib4>=1.3 & fib4<2 & lsm_ge8==1))
 m<-svymean(~a+k+ka+na+ky+ny,z)
 e<-svycontrast(m,quote(a*(ky/ka-ny/na)))
 ci<-coef(e)[[1]]+c(-1,1)*qt(.975,degf(z))*SE(e)[[1]]
 q<-coef(svyquantile(~fib4,subset(z,k==1 & lsm_ge8==1),.5,ci=FALSE))[[1]]
 data.frame(period=p,older_share=coef(m)[['a']],kidney_frequency=prevalence,median=q,estimate=coef(e)[[1]],low=ci[1],high=ci[2],df=degf(z))
})
res<-do.call(rbind,res)
m<-read.csv(file.path(out,'coordinated_strategy_metrics.csv'))
m<-subset(m,scenario=='Joint coordinated' & outcome=='lsm_ge8' & strategy=='Fixed FIB-4' & metric=='Sensitivity')
v<-m$se^2
df<-sum(v)^2/sum(v^2/m$design_df)
delta<-diff(m$estimate)*100
ci<-delta+c(-1,1)*qt(.975,df)*sqrt(sum(v))*100
cross<-data.frame(estimate=delta,low=ci[1],high=ci[2],df=df)
print(res);print(cross)
write.csv(res,file.path(out,'age_standardized_burden.csv'),row.names=FALSE)
write.csv(cross,file.path(out,'coordinated_period_difference.csv'),row.names=FALSE)
