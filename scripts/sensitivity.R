
if(.Platform$OS.type=='windows') invisible(Sys.setlocale('LC_ALL','English_United States.utf8'))
lines<-readLines('scripts/survey.R',warn=FALSE)
eval(parse(text=lines[seq_len(grep('^prevalence_rows <-',lines)[1]-1)]))
outdir<-file.path(root,'outputs/sensitivity')
allx<-read.csv(file.path(outdir,'measurement_scenarios.csv'),stringsAsFactors=FALSE)
strategies<-c('Fixed FIB-4'='fib4_fixed_positive','Age-adapted FIB-4'='fib4_age_positive','SAFE'='safe_positive')
perf<-paired<-counts<-common<-list()
for(sc in unique(allx$scenario)) {
 d<-allx[allx$scenario==sc,];d$period<-factor(d$period,levels=c('2017-March 2020','August 2021-August 2023'))
 for(p in levels(d$period)) {
  des<-make_design(p);ds<-des[which(des$variables$base_masld==1 & des$variables$kidney_abnormal==1),]
  counts[[length(counts)+1]]<-data.frame(scenario=sc,period=p,n=nrow(ds$variables),events=sum(ds$variables$lsm_ge8))
  for(y in c('lsm_ge8','lsm_ge12')) {
   for(nm in names(strategies)) {
    z<-strategy_metrics(ds,strategies[[nm]],y,nm,y,p,'Kidney abnormality');z$scenario<-sc
    np<-z[z$metric=='NPV',];np$metric<-'Residual risk among negative';np$estimate<-1-np$estimate
    lo<-np$ci_low;np$ci_low<-1-np$ci_high;np$ci_high<-1-lo
    perf[[length(perf)+1]]<-rbind(z,np)
   }
   z<-paired_strategy_comparison(ds,'fib4_fixed_positive','fib4_age_positive',y,'Fixed FIB-4','Age-adapted FIB-4',y,p,'Kidney abnormality');z$scenario<-sc;paired[[length(paired)+1]]<-z
  }
  cc<-ds[complete.cases(ds$variables[,c('fib4','safe','lsm_ge8')]),]
  for(nm in names(strategies)) {
   z<-strategy_metrics(cc,strategies[[nm]],'lsm_ge8',nm,'lsm_ge8',p,'Common complete cases');z$scenario<-sc;common[[length(common)+1]]<-z
  }
 }
}
wr<-function(x,n)write.csv(do.call(rbind,x),file.path(outdir,paste0(n,'.csv')),row.names=FALSE,na='')
wr(perf,'coordinated_strategy_metrics');wr(paired,'coordinated_paired_tradeoffs');wr(counts,'coordinated_counts');wr(common,'common_denominator_metrics')
# Independent capacity recomputation and stored replicate diagnostics.
allocate<-function(s,w,q) {
 vals<-sort(unique(s),decreasing=TRUE);a<-numeric(length(s));remain<-q*sum(w)
 for(v in vals) {ii<-which(s==v);take<-max(0,min(1,remain/sum(w[ii])));if(!is.finite(take))take<-0;a[ii]<-take;remain<-remain-take*sum(w[ii]);if(remain<=1e-8)break}
 a
}
logs<-cap<-list();saved<-list();set.seed(20261103)
for(p in c('2017-March 2020','August 2021-August 2023')) {
 d<-allx[allx$scenario=='Native',];des<-make_design(p)
 rd<-as.svrepdesign(des,type='bootstrap',replicates=1000,mse=TRUE)
 keep<-with(rd$variables,base_masld==1 & kidney_abnormal==1 & complete.cases(fib4,safe,lsm_ge8));rd<-rd[which(keep %in% TRUE),];x<-rd$variables;y<-x$lsm_ge8
 fun<-function(w){a<-allocate(x$fib4,w,.35);b<-allocate(x$safe,w,.35);c(FIB4_sensitivity=sum(w*y*a)/sum(w*y),SAFE_sensitivity=sum(w*y*b)/sum(w*y),difference_sensitivity=sum(w*y*(b-a))/sum(w*y),difference_detected1000=1000*sum(w*y*(b-a))/sum(w))}
 full<-fun(weights(rd,type='sampling'));rw<-weights(rd,type='analysis');reps<-sapply(seq_len(ncol(rw)),function(j)fun(rw[,j]))
 stopifnot(all(is.finite(reps)))
 variance<-rowSums(sweep(reps,1,full,'-')^2*rep(rd$rscales,each=length(full)))*rd$scale
 se<-sqrt(variance);cr<-qt(.975,degf(rd))
 cap[[p]]<-data.frame(period=p,metric=names(full),estimate=full,se=se,ci_low=full-cr*se,ci_high=full+cr*se)
 logs[[p]]<-data.frame(analysis='Capacity 35% audit',period=p,requested=ncol(rw),valid=ncol(rw),failed=0,scale=rd$scale,rscale_min=min(rd$rscales),rscale_max=max(rd$rscales),df=degf(rd),seed=20261103)
 saved[[p]]<-list(point=full,replicates=reps,scale=rd$scale,rscales=rd$rscales,variance=variance,df=degf(rd))
}
wr(cap,'capacity35_replication');wr(logs,'bootstrap_diagnostics');saveRDS(saved,file.path(outdir,'capacity35_replicates.rds'))
print(do.call(rbind,counts));print(do.call(rbind,paired)[do.call(rbind,paired)$metric=='Missed cases per 1000 difference',c('scenario','period','outcome','difference','ci_low','ci_high')])
