
source('scripts/survey.R')
library(foreign)
yes <- function(x) !is.na(x) & x == 1
for(v in c('prediabetes_report','diabetes_treatment','bp_treatment','lipid_treatment')) d[[v]] <- 0L
for (p in levels(d$period)) {
  pre <- p == levels(d$period)[1]
  folder <- if (pre) 'data/raw_2017_2020' else 'data/raw'
  diq <- read.xport(file.path(folder, if(pre) 'P_DIQ.xpt' else 'DIQ_L.xpt'))
  bpq <- read.xport(file.path(folder, if(pre) 'P_BPQ.xpt' else 'BPQ_L.xpt'))
  ii <- which(d$period == p); j <- match(d$SEQN[ii], diq$SEQN); k <- match(d$SEQN[ii], bpq$SEQN)
  d$prediabetes_report[ii] <- as.integer(yes(diq$DIQ160[j]))
  d$diabetes_treatment[ii] <- as.integer(yes(diq$DIQ050[j]) | yes(diq$DIQ070[j]))
  d$bp_treatment[ii] <- as.integer(yes(bpq[[if(pre) 'BPQ050A' else 'BPQ150']][k]))
  d$lipid_treatment[ii] <- as.integer(yes(bpq[[if(pre) 'BPQ100D' else 'BPQ101D']][k]))
}
d$diabetes_extended <- as.integer(d$diabetes == 1 | d$diabetes_treatment == 1)
# Add observed positive treatment/prediabetes criteria; structural skips are not imputed as confirmed negatives.
d$cmrf_extended <- as.integer(d$cmrf_any == 1 | d$prediabetes_report == 1 |
  d$diabetes_treatment == 1 | d$bp_treatment == 1 | d$lipid_treatment == 1)
d$masld_extended <- as.integer(d$vcte_reliable == 1 & d$steatosis_248 == 1 &
  d$cmrf_extended == 1 & d$masld_alcohol == 1 & d$no_active_viral == 1)
d$safe_extended <- d$safe + 62.85 * (d$diabetes_extended - d$diabetes)
d$lsm_ge10 <- as.integer(d$LUXSMED >= 10)
designs <- setNames(lapply(levels(d$period), make_design), levels(d$period))
set.seed(20261026)
writeout <- function(x, name) write.csv(x, file.path(outdir, paste0(name,'.csv')), row.names=FALSE, na='')
allrows <- function(z) do.call(rbind,z)

# Fractional allocation at a tied boundary exactly attains the specified weighted capacity.
allocate <- function(s, w, q, constraint=rep(1,length(s))) {
  o <- order(s, decreasing=TRUE); ss <- s[o]; ww <- w[o]*constraint[o]
  ends <- c(which(diff(ss)!=0),length(ss)); cw <- cumsum(ww)[ends]
  target <- q*sum(ww); b <- which(cw >= target - 1e-10)[1]
  cutoff <- ss[ends[b]]; prior <- if(b>1) cw[b-1] else 0
  tied <- sum(w[s==cutoff]*constraint[s==cutoff])
  frac <- if(tied>0) max(0,min(1,(target-prior)/tied)) else 0
  as.numeric(s>cutoff)+frac*as.numeric(s==cutoff)
}
measure <- function(a,w,y) c(sensitivity=sum(w*y*a)/sum(w*y),assessment=sum(w*a)/sum(w),detected1000=1000*sum(w*y*a)/sum(w))
jk <- function(rd, fun) {
  w <- as.numeric(weights(rd, type='sampling')); rw <- weights(rd,type='analysis')
  full <- fun(w); reps <- sapply(seq_len(ncol(rw)),function(j)fun(rw[,j]))
  se <- sqrt(rowSums(sweep(reps,1,full,'-')^2 * rep(rd$rscales,each=length(full)))*rd$scale)
  data.frame(metric=names(full),estimate=as.numeric(full),se=se,
    ci_low=full-qt(.975,degf(rd))*se,ci_high=full+qt(.975,degf(rd))*se,design_df=degf(rd),row.names=NULL)
}
capacity <- list(); age <- list(); standardized <- list(); balance <- list(); diagnostics <- list(); extended <- list(); qa <- list()
for(p in names(designs)) {
  des <- designs[[p]]
  fullrd <- as.svrepdesign(des,type='bootstrap',replicates=1000,mse=TRUE)
  for(g in 0:1) {
    ds <- des[which(des$variables$base_masld==1 & des$variables$kidney_abnormal==g &
      complete.cases(des$variables[,c('fib4','safe','lsm_ge8')])),]
    x <- ds$variables; y <- x$lsm_ge8; rd <- fullrd[match(x$SEQN,fullrd$variables$SEQN),]
    for(q in c(seq(.1,.9,.05),-1,-2)) {
      f <- function(w) {
        budget <- if(q == -1) weighted.mean(x$fib4>=1.3,w) else q
        target <- if(q == -2) .8 else budget
        constraint <- if(q == -2) y else rep(1,length(y))
        a <- allocate(x$fib4,w,target,constraint); b <- allocate(x$safe,w,target,constraint)
        ma <- measure(a,w,y); mb <- measure(b,w,y)
        c(setNames(ma,paste0('FIB4_',names(ma))),setNames(mb,paste0('SAFE_',names(mb))),
          setNames(mb-ma,paste0('difference_',names(ma))))
      }
      z <- jk(rd,f); z$period <- p;z$kidney <- g;z$scenario <- if(q == -1)'Fixed-FIB4 capacity' else if(q == -2)'80% sensitivity' else sprintf('Capacity %.0f%%',100*q)
      z$capacity <- q;z$n <- nrow(x);z$events <- sum(y);capacity[[length(capacity)+1]] <- z
      if(q>0) {
        w <- weights(ds); a <- allocate(x$fib4,w,q);b <- allocate(x$safe,w,q)
        stopifnot(abs(weighted.mean(a,w)-q)<1e-8,abs(weighted.mean(b,w)-q)<1e-8)
      }
    }
    # Older adults reclassified from positive to negative by the age threshold.
    old <- des[which(des$variables$base_masld==1 & des$variables$kidney_abnormal==g &
      des$variables$RIDAGEYR>=65 & !is.na(des$variables$fib4)),]
    old$variables$reclassified <- as.integer(old$variables$fib4>=1.3 & old$variables$fib4<2)
    z <- binary_estimate(old,'reclassified','Reclassified share',p,as.character(g));age[[length(age)+1]] <- z
    re <- old[old$variables$reclassified==1,]
    for(v in c('lsm_ge8','lsm_ge10','lsm_ge12','diabetes','kidney_egfr_only','kidney_acr_only')) {
      z <- binary_estimate(re,v,v,p,as.character(g));age[[length(age)+1]] <- z
    }
    # Sensitivity definition incorporates only additional observed positive criteria.
    ex <- des[which(des$variables$masld_extended==1 & des$variables$kidney_abnormal==g),]
    for(s in c('fib4_fixed_positive','fib4_age_positive','safe_extended')) {
      ex$variables$extended_positive <- if(s=='safe_extended')as.integer(ex$variables$safe_extended>=0) else ex$variables[[s]]
      xx <- ex[complete.cases(ex$variables[,c('extended_positive','lsm_ge8')]),]
      yy <- xx$variables$lsm_ge8;aa <- xx$variables$extended_positive
      xx$variables$tp_ext <- yy*aa; xx$variables$miss_ext <- yy*(1-aa)
      mm <- svymean(~tp_ext+miss_ext+lsm_ge8+extended_positive,xx)
      sens <- svycontrast(mm,quote(tp_ext/lsm_ge8));ass <- svycontrast(mm,quote(extended_positive));miss <- svycontrast(mm,quote(miss_ext*1000))
      for(nm in c('sensitivity','assessment','not_referred1000')) {
        zz <- switch(nm,sensitivity=sens,assessment=ass,not_referred1000=miss)
        val <- as.numeric(coef(zz));se <- as.numeric(SE(zz))
        extended[[length(extended)+1]] <- data.frame(period=p,kidney=g,strategy=s,metric=nm,n=nrow(xx),events=sum(yy),estimate=val,ci_low=val-crit_t(xx)*se,ci_high=val+crit_t(xx)*se)
      }
    }
    qa[[length(qa)+1]] <- data.frame(period=p,kidney=g,primary_n=sum(des$variables$base_masld==1 & des$variables$kidney_abnormal==g,na.rm=T),extended_n=nrow(ex),paired_n=nrow(x))
  }
  # Covariate-standardized, noncausal comparison in the overlap population.
  ds <- des[which(des$variables$base_masld==1 & complete.cases(des$variables[,c('kidney_abnormal','RIDAGEYR','female','diabetes','BMXBMI','fib4','safe','lsm_ge8')])),]
  x <- ds$variables;g <- x$kidney_abnormal;y <- x$lsm_ge8;rd <- fullrd[match(x$SEQN,fullrd$variables$SEQN),]
  overlap <- function(w,details=FALSE) {
    fit <- glm(g~RIDAGEYR+I(RIDAGEYR^2)+female+diabetes+BMXBMI,data=x,weights=w/mean(w),family=quasibinomial())
    e <- fitted(fit); ww <- w*ifelse(g==1,1-e,e)
    if(details) return(list(e=e,w=ww,fit=fit))
    ans <- c()
    for(j in 0:1) {
      keep <- g==j;wj <- ww[keep];yj <- y[keep]
      vals <- c(prevalence=weighted.mean(yj,wj))
      for(nm in c('fixed','age','safe')) {
        a <- switch(nm,fixed=x$fib4[keep]>=1.3,age=x$fib4_age_positive[keep],safe=x$safe[keep]>=0)
        vals <- c(vals,setNames(measure(a,wj,yj),paste0(nm,'_',names(measure(a,wj,yj)))))
      }
      ans <- c(ans,setNames(vals,paste0('group',j,'_',names(vals))))
    }
    a <- ans[grepl('^group0_',names(ans))];b <- ans[grepl('^group1_',names(ans))]
    c(ans,setNames(unname(b-a),sub('group0_','difference_',names(a))))
  }
  z <- jk(rd,overlap);z$period <- p;z$n <- nrow(x);standardized[[length(standardized)+1]] <- z
  w <- weights(ds); zz <- overlap(w,TRUE)
  for(v in c('RIDAGEYR','female','diabetes','BMXBMI')) {
    value <- x[[v]];m <- sapply(0:1,function(j)weighted.mean(value[g==j],w[g==j]));
    variance <- sapply(0:1,function(j)weighted.mean((value[g==j]-m[j+1])^2,w[g==j]))
    mo <- sapply(0:1,function(j)weighted.mean(value[g==j],zz$w[g==j]))
    balance[[length(balance)+1]] <- data.frame(period=p,variable=v,mean0=m[1],mean1=m[2],overlap0=mo[1],overlap1=mo[2],smd_before=(m[2]-m[1])/sqrt(mean(variance)),smd_after=(mo[2]-mo[1])/sqrt(mean(variance)))
  }
  for(j in 0:1) diagnostics[[length(diagnostics)+1]] <- data.frame(period=p,kidney=j,n=sum(g==j),events=sum(y[g==j]),propensity_min=min(zz$e[g==j]),propensity_max=max(zz$e[g==j]),effective_n=sum(zz$w[g==j])^2/sum(zz$w[g==j]^2),max_overlap_factor=max(if(j==1)1-zz$e[g==j] else zz$e[g==j]))
}
writeout(allrows(capacity),'capacity_matched_comparison');writeout(allrows(age),'age_reclassification');writeout(allrows(standardized),'overlap_standardized_comparison');writeout(allrows(balance),'overlap_balance');writeout(allrows(diagnostics),'overlap_diagnostics');writeout(allrows(extended),'treatment_inclusive_sensitivity');writeout(allrows(qa),'sample_counts')

