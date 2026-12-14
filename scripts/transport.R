# Post hoc exploratory transport of one assessment-matched SAFE threshold.

if(.Platform$OS.type=='windows') invisible(Sys.setlocale('LC_ALL','English_United States.utf8'))
lines<-readLines('scripts/survey.R',warn=FALSE)
eval(parse(text=lines[seq_len(grep('^prevalence_rows <-',lines)[1]-1)]))
xx<-ww<-rdlist<-list()
set.seed(20261101)
for(p in names(designs)) {
  des<-designs[[p]]
  keep<-with(des$variables,base_masld==1 & kidney_abnormal==1 & complete.cases(fib4,safe,lsm_ge8))
  ds<-des[which(keep %in% TRUE),]
  rd<-as.svrepdesign(des,type='bootstrap',replicates=1000,mse=TRUE)
  rd<-rd[match(ds$variables$SEQN,rd$variables$SEQN),]
  xx[[p]]<-ds$variables;ww[[p]]<-as.numeric(weights(ds));rdlist[[p]]<-rd
}
# Deterministic SAFE >=c rule. Minimize absolute deviation from early FIB-4's
# weighted assessment share over observed SAFE values. Equal deviations select
# the smaller assessment share; exact ties in SAFE remain together.
select_cutoff<-function(s,w,q) {
  values<-sort(unique(s),decreasing=TRUE)
  idx<-match(s,values)
  group_weights<-as.numeric(rowsum(w,idx,reorder=FALSE)[match(seq_along(values),as.integer(rownames(rowsum(w,idx,reorder=FALSE)))),1])
  shares<-cumsum(group_weights)/sum(w)
  o<-order(abs(shares-q),shares)
  values[o[1]]
}
measure<-function(x,w,cutoff,score) {
  a<-as.numeric(x[[score]]>=cutoff);y<-x$lsm_ge8
  c(assessment=weighted.mean(a,w),sensitivity=sum(w*y*a)/sum(w*y),
    detected1000=1000*sum(w*y*a)/sum(w),not_referred1000=1000*sum(w*y*(1-a))/sum(w))
}
calc<-function(w1,w2) {
  x1<-xx[[1]];q<-weighted.mean(x1$fib4>=1.3,w1)
  c0<-select_cutoff(x1$safe,w1,q)
  ans<-c(early_target=q,cutoff=c0)
  for(j in 1:2) {
    x<-xx[[j]];w<-if(j==1)w1 else w2
    f<-measure(x,w,1.3,'fib4');s<-measure(x,w,c0,'safe')
    vals<-c(setNames(f,paste0('FIB4_',names(f))),setNames(s,paste0('SAFE_',names(s))),setNames(s-f,paste0('difference_',names(f))))
    ans<-c(ans,setNames(vals,paste0(if(j==1)'earlier_' else 'later_',names(vals))))
  }
  ans
}
full<-calc(ww[[1]],ww[[2]])
r1<-weights(rdlist[[1]],type='analysis');r2<-weights(rdlist[[2]],type='analysis')
# Propagate the two independent variance components with their own survey
# bootstrap scaling factors. Early replicates reselect the threshold and hence
# propagate threshold uncertainty into later-period performance. Later replicates
# resample evaluation participants with the original early threshold held fixed.
v<-list(); replicate_store<-list()
for(j in 1:2) {
  rw<-if(j==1)r1 else r2
  reps<-sapply(seq_len(ncol(rw)),function(b)if(j==1)calc(rw[,b],ww[[2]]) else calc(ww[[1]],rw[,b]))
  stopifnot(all(is.finite(reps))); replicate_store[[j]]<-reps
  v[[j]]<-rowSums(sweep(reps,1,full,'-')^2*rep(rdlist[[j]]$rscales,each=length(full)))*rdlist[[j]]$scale
}
se<-sqrt(v[[1]]+v[[2]])
df<-welch_df(sqrt(v[[1]]),sqrt(v[[2]]),degf(rdlist[[1]]),degf(rdlist[[2]]));cr<-qt(.975,df)
z<-data.frame(metric=names(full),estimate=as.numeric(full),se=se,ci_low=full-cr*se,ci_high=full+cr*se,design_df=df,row.names=NULL)
write.csv(z,file.path(outdir,'safe_threshold_transport.csv'),row.names=FALSE,na='')
info<-data.frame(period=names(xx),n=sapply(xx,nrow),events=sapply(xx,function(x)sum(x$lsm_ge8)),
                 threshold=sprintf('%.17g',unname(full['cutoff'])),replicates=1000,seed=20261101,
                 full_design_df=sapply(designs,degf),paired_domain_df=sapply(rdlist,degf),
                 selection='minimum absolute assessment-share deviation; ties choose smaller share',
                 post_hoc=TRUE)
write.csv(info,file.path(outdir,'safe_threshold_transport_design.csv'),row.names=FALSE)
print(info);print(z[z$metric %in% c('cutoff','early_target','earlier_SAFE_assessment','later_FIB4_assessment','later_SAFE_assessment','later_difference_assessment','later_FIB4_sensitivity','later_SAFE_sensitivity','later_difference_sensitivity','later_difference_detected1000'),])

saveRDS(list(point=full,replicates=replicate_store,variances=v,scale=sapply(rdlist,function(x)x$scale),rscales=lapply(rdlist,function(x)x$rscales),df=df),file.path(outdir,'transport_replicates.rds'))
diag<-do.call(rbind,lapply(1:2,function(j)data.frame(analysis='Transport uncertainty component',period=names(rdlist)[j],requested=ncol(replicate_store[[j]]),valid=sum(apply(replicate_store[[j]],2,function(x)all(is.finite(x)))),failed=sum(!apply(replicate_store[[j]],2,function(x)all(is.finite(x)))),scale=rdlist[[j]]$scale,rscale_min=min(rdlist[[j]]$rscales),rscale_max=max(rdlist[[j]]$rscales),df=degf(rdlist[[j]]),seed=20261101)))
write.csv(diag,file.path(outdir,'transport_bootstrap_diagnostics.csv'),row.names=FALSE)
