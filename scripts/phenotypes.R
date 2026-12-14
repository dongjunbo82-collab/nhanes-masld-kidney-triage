

if (.Platform$OS.type=='windows') Sys.setlocale('LC_ALL','English_United States.utf8')
primary_lines <- readLines('scripts/survey.R', warn=FALSE)
stop_line <- grep('^prevalence_rows <-', primary_lines)[1]
eval(parse(text=primary_lines[seq_len(stop_line-1)]))
writeout <- function(x, name) write.csv(x, file.path(outdir,paste0(name,'.csv')),row.names=FALSE,na='')
qweighted <- function(x,w,probs=c(.25,.5,.75)) {
  ii <- order(x); x <- x[ii]; w <- w[ii]; cw <- cumsum(w)/sum(w)
  sapply(probs,function(q)x[which(cw>=q)[1]])
}
mean_row <- function(ds,v,period,scope) {
  ds <- ds[which(is.finite(ds$variables[[v]])),]
  a <- svymean(as.formula(paste0('~',v)),ds); est <- as.numeric(coef(a));se<-as.numeric(SE(a)); cr<-crit_t(ds)
  q <- qweighted(ds$variables[[v]],as.numeric(weights(ds)))
  data.frame(period=period,scope=scope,variable=v,n=nrow(ds$variables),estimate=est,se=se,
             ci_low=est-cr*se,ci_high=est+cr*se,design_df=degf(ds),q25=q[1],median=q[2],q75=q[3])
}
event_des <- list(); event_dist <- list(); phenotype_counts<-list(); phenotype_metrics<-list()
category_vars <- c('kidney_egfr_only','kidney_acr_only','kidney_both','kidney_other_marker_missing')
for(p in names(designs)) {
  des<-designs[[p]]; gd<-subset(des,base_masld==1 & kidney_abnormal==1)
  stopifnot(all(rowSums(gd$variables[,category_vars])==1))
  ed<-gd[which(gd$variables$lsm_ge8==1 & is.finite(gd$variables$fib4)),]
  x<-ed$variables
  ed$variables$fib4_lt1<-as.integer(x$fib4<1)
  ed$variables$fib4_1_13<-as.integer(x$fib4>=1 & x$fib4<1.3)
  ed$variables$fib4_13_2<-as.integer(x$fib4>=1.3 & x$fib4<2)
  ed$variables$fib4_ge2<-as.integer(x$fib4>=2)
  for(v in c('RIDAGEYR','age65','female','diabetes','LBXSASSI','LBXSATSI','LBXPLTSI','fib4',
             'fib4_lt1','fib4_1_13','fib4_13_2','fib4_ge2','fib4_fixed_positive')) {
    event_dist[[length(event_dist)+1]]<-mean_row(ed,v,p,'LSM >=8 and FIB-4 complete')
  }
  event_des[[p]]<-ed
  for(v in category_vars) {
    z<-binary_estimate(gd,v,'Share of kidney-abnormality group',p,v)
    cd<-gd[which(gd$variables[[v]]==1),]
    z$category_n<-nrow(cd$variables);z$lsm8_events<-sum(cd$variables$lsm_ge8==1)
    phenotype_counts[[length(phenotype_counts)+1]]<-z
    z<-binary_estimate(cd,'lsm_ge8','LSM >=8 prevalence',p,v)
    if(z$estimate %in% c(0,1)) z[,c('se','ci_low','ci_high')]<-NA_real_
    phenotype_metrics[[length(phenotype_metrics)+1]]<-cbind(z,metric='Prevalence',strategy='All participants')
    # Incomplete-other-marker cells are counted but not used for strategy comparisons.
    if(v=='kidney_other_marker_missing')next
    for(s in c('FIB-4 fixed >=1.3','FIB-4 age-adjusted','SAFE >=0')) {
      z<-strategy_metrics(cd,strategies[[s]],'lsm_ge8',s,'LSM >=8 kPa',p,v)
      z<-z[z$metric %in% c('Sensitivity','Secondary-assessment rate','Missed cases per 1000'),]
      # A boundary proportion has no empirical Taylor variance; do not imply
      # certainty with a degenerate 100%-100% interval in these sparse cells.
      boundary<-z$metric %in% c('Sensitivity','Secondary-assessment rate') & z$estimate %in% c(0,1)
      z[boundary,c('se','ci_low','ci_high')]<-NA_real_
      # Align with the prevalence output; keep score-specific denominators explicit.
      phenotype_metrics[[length(phenotype_metrics)+1]]<-z[,c('period','subgroup','outcome','n','events','estimate','se','ci_low','ci_high','design_df','metric','strategy')]
    }
  }
}
dist<-do.call(rbind,event_dist)
writeout(dist,'lsm8_fib4_complete_distribution')
diffs<-merge(subset(dist,period==names(designs)[1]),subset(dist,period==names(designs)[2]),by=c('scope','variable'),suffixes=c('_pre','_post'))
diffs$difference<-diffs$estimate_post-diffs$estimate_pre
diffs$se_difference<-sqrt(diffs$se_pre^2+diffs$se_post^2)
diffs$df_difference<-welch_df(diffs$se_pre,diffs$se_post,diffs$design_df_pre,diffs$design_df_post)
diffs$ci_low_difference<-diffs$difference-qt(.975,diffs$df_difference)*diffs$se_difference
diffs$ci_high_difference<-diffs$difference+qt(.975,diffs$df_difference)*diffs$se_difference
writeout(diffs,'lsm8_fib4_complete_differences')
writeout(do.call(rbind,phenotype_counts),'exclusive_kidney_phenotype_counts')
writeout(do.call(rbind,phenotype_metrics),'exclusive_kidney_phenotype_performance')

# Two age strata avoid fitting a multivariable model to the small event domain.
# The target is the arithmetic mean of the two period-specific age distributions
# among FIB-4-complete LSM-positive participants, re-estimated in every replicate.
xx<-lapply(event_des,function(ed)ed$variables)
ww<-lapply(event_des,function(ed)as.numeric(weights(ed)))
calc<-function(w1,w2) {
  w<-list(w1,w2);share<-matrix(0,2,2);sens<-matrix(0,2,2)
  for(j in 1:2)for(a in 0:1) {
    k<-xx[[j]]$age65==a
    share[j,a+1]<-sum(w[[j]][k])/sum(w[[j]])
    sens[j,a+1]<-weighted.mean(xx[[j]]$fib4_fixed_positive[k],w[[j]][k])
  }
  ref<-colMeans(share);std<-as.numeric(sens %*% ref)
  crude<-rowSums(share*sens)
  composition<-sum((share[2,]-share[1,])*colMeans(sens))
  stopifnot(abs((crude[2]-crude[1])-(std[2]-std[1])-composition)<1e-10)
  c(crude_earlier=crude[1],crude_later=crude[2],crude_difference=crude[2]-crude[1],
    standardized_earlier=std[1],standardized_later=std[2],standardized_difference=std[2]-std[1],
    age_composition_component=composition,target_age65_share=ref[2])
}
set.seed(20261027)
full<-calc(ww[[1]],ww[[2]])
variances<-list();rds<-list()
for(j in 1:2) {
  rd<-as.svrepdesign(designs[[j]],type='bootstrap',replicates=1000,mse=TRUE)
  rd<-rd[match(xx[[j]]$SEQN,rd$variables$SEQN),]
  rw<-weights(rd,type='analysis');rds[[j]]<-rd
  reps<-sapply(seq_len(ncol(rw)),function(b)if(j==1)calc(rw[,b],ww[[2]]) else calc(ww[[1]],rw[,b]))
  variances[[j]]<-rowSums(sweep(reps,1,full,'-')^2*rep(rd$rscales,each=length(full)))*rd$scale
}
se<-sqrt(variances[[1]]+variances[[2]])
dfs<-welch_df(sqrt(variances[[1]]),sqrt(variances[[2]]),degf(rds[[1]]),degf(rds[[2]]))
ans<-data.frame(metric=names(full),estimate=as.numeric(full),se=se,ci_low=full-qt(.975,dfs)*se,
                ci_high=full+qt(.975,dfs)*se,design_df=dfs,row.names=NULL)
writeout(ans,'temporal_age_standardized_sensitivity')
cells<-list()
for(j in 1:2)for(a in 0:1) {
  ds<-event_des[[j]]; ds<-ds[which(ds$variables$age65==a),]
  z<-binary_estimate(ds,'fib4_fixed_positive','Fixed FIB-4 sensitivity',names(designs)[j],if(a==0)'Age <65' else 'Age >=65')
  z$target_share<-if(a==1)full['target_age65_share'] else 1-full['target_age65_share']
  cells[[length(cells)+1]]<-z
}
writeout(do.call(rbind,cells),'temporal_age_standardization_cells')
print(ans);cat('PASS: exclusive categories partition the primary cohort; age decomposition identity holds\n')
