invisible(Sys.setlocale('LC_ALL','English_United States.utf8'))
src <- readLines('scripts/survey.R',warn=FALSE)
eval(parse(text=src[1:23]))
out <- 'outputs/sensitivity'
members <- if(file.exists(file.path(out,'aohep_members.csv'))) read.csv(file.path(out,'aohep_members.csv')) else NULL
results <- list()
for(i in 1:2){
  z <- designs[[i]]
  z <- update(z, fixed=as.numeric(fib4>=1.3), alt=as.numeric(fib4>=ifelse(RIDAGEYR>=65,2,1.3)),
              strict=as.numeric(fib4>=ifelse(RIDAGEYR>65,2,1.3)), pick=as.numeric(safe>=0))
  base <- subset(z,base_masld==1 & !is.na(kidney_abnormal))
  k <- subset(base,kidney_abnormal==1 & !is.na(fib4))
  both <- subset(k,!is.na(safe))
  stat <- function(des,v,mult=100,prop=TRUE,df=degf(des)){
    if(!length(v)) return('NE')
    des$variables$value <- as.numeric(v)
    m <- svymean(~value,des,na.rm=TRUE)
    a <- coef(m)[1]*mult
    if(SE(m)[1]<1e-12) return(sprintf('%.1f (NE)',a))
    ci <- a+c(-1,1)*qt(.975,max(1,df))*SE(m)[1]*mult
    if(prop) ci <- pmin(mult,pmax(0,ci))
    sprintf('%.1f (%.1f to %.1f)',a,ci[1],ci[2])
  }
  add <- function(section,...){
    results[[length(results)+1]] <<- c(section,c('Earlier','Later')[i],...)
  }
  for(g in 1:0){
    s <- subset(base,kidney_abnormal==g)
    x <- s$variables
    add('baseline',g,nrow(x),stat(s,x$RIDAGEYR,1,FALSE),stat(s,x$age65),stat(s,x$female),stat(s,x$diabetes),stat(s,x$BMXBMI,1,FALSE),stat(s,x$lsm_ge8),stat(s,x$lsm_ge12),sum(!is.na(x$fib4)),sum(!is.na(x$safe)))
    s <- subset(s,!is.na(fib4))
    old <- subset(s,age65==1)
    band <- subset(old,fixed==1 & alt==0)
    x <- s$variables
    add('parts',g,stat(s,x$age65),stat(old,old$variables$fixed-old$variables$alt),stat(band,band$variables$lsm_ge8),stat(s,(x$fixed-x$alt)*x$lsm_ge8,1000))
  }
  if (!is.null(members)) {
  prior <- subset(z, SEQN %in% members$SEQN & kidney_abnormal==1)
  for(v in c('Age >65','SAFE')){
    s <- if(v=='SAFE') subset(prior,!is.na(safe)) else prior
    x <- s$variables
    change <- (if(v=='SAFE') x$pick else x$strict)-x$fixed
    add('prior',v,nrow(x),sum(x$lsm_ge8),stat(s,change,1000,FALSE),stat(s,change*x$lsm_ge8,1000,FALSE))
  }
  }
  for(rule in c('All','Older','Age >65','CAP 274','Both changes')){
    s <- switch(rule,Older=subset(k,age65==1),'CAP 274'=subset(k,LUXCAPM>=274),'Both changes'=subset(k,LUXCAPM>=274),k)
    x <- s$variables
    change <- x$fixed-if(rule %in% c('Age >65','Both changes')) x$strict else x$alt
    for(h in if(rule %in% c('All','Older')) c(8,10,12) else 8){
      y <- x$LUXSMED>=h
      add('age',rule,h,paste(nrow(x),sum(y),sep='/'),stat(s,change,1000,FALSE),stat(s,change*y,1000,FALSE),stat(s[y,],-change[y],100,FALSE))
    }
  }
  for(v in c('fixed','alt','pick')){
    s <- if(v=='pick') both else k
    x <- s$variables
    y <- x$LUXSMED>=10
    a <- x[[v]]
    add('ten',v,paste(nrow(x),sum(y),sep='/'),stat(s[y,],a[y],df=degf(s)),stat(s[!y,],1-a[!y],df=degf(s)),stat(s,a),stat(s,a*y,1000),stat(s,(1-a)*y,1000),stat(s[a==0,],y[a==0],df=degf(s)))
  }
  x <- both$variables
  for(f in 0:1)for(u in 0:1){
    flag <- x$fixed==f & x$pick==u
    s <- both[flag,]
    add('cross',paste(f,u,sep='/'),sum(flag),stat(both,flag),sapply(c(8,10,12),function(h)stat(s,s$variables$LUXSMED>=h)),stat(both,flag*x$lsm_ge8,1000))
  }
  band <- subset(both,age65==1 & fixed==1 & alt==0)
  y <- band$variables$lsm_ge8
  for(v in c('All','None','SAFE')){
    a <- switch(v,All=rep(1,length(y)),None=rep(0,length(y)),SAFE=band$variables$pick)
    add('band',v,length(y),sum(a),sum(y*a),stat(band,a,1000),stat(band,a*y,1000),stat(band,(1-a)*y,1000))
  }
  for(rule in c('Primary','CAP 274')){
    s <- if(rule=='Primary') both else subset(both,LUXCAPM>=274)
    x <- s$variables
    add('switch',rule,nrow(x),stat(s,x$pick-x$fixed,1000,FALSE),stat(s,(x$pick-x$fixed)*x$lsm_ge8,1000,FALSE))
  }
}
for(section in unique(sapply(results,'[',1))){
  tab <- do.call(rbind,Filter(function(x)x[1]==section,results))
  labels <- switch(section,
    prior='rule n events change_assessed_per1000 change_detected_per1000',
    baseline='kidney n age age65_pct female_pct diabetes_pct bmi lsm8_pct lsm12_pct fib4_n safe_n',
    age='rule cutoff n_events avoided_per1000 additional_unselected_per1000 sensitivity_change_pp',
    parts='kidney older_pct reclassified_pct positive_pct additional_unselected_per1000',
    ten='rule n_events sensitivity_pct specificity_pct selection_pct detected_per1000 unselected_positive_per1000 residual_pct',
    cross='fixed_safe n share_pct lsm8_pct lsm10_pct lsm12_pct detected_cell_per1000',
    band='rule n selected detected selected_per1000 detected_per1000 unselected_positive_per1000',
    switch='definition n extra_assessments_per1000 extra_detections_per1000')
  colnames(tab) <- c('section','period',strsplit(labels,' ')[[1]])
  write.csv(tab[,-1],file.path(out,paste0('clinical_',section,'.csv')),row.names=FALSE)
}


source('scripts/thresholds.R')
