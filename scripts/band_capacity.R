# Matched assessment volume within the older reclassification group
args <- commandArgs(trailingOnly = TRUE)
if (length(args)) {
  library(survey)
  options(survey.lonely.psu = "adjust")
  d <- read.csv(args[1])
  outdir <- args[2]
} else {
  .libPaths(c(".r_libs", .libPaths()))
  library(survey)
  options(survey.lonely.psu = "adjust")
  d <- read.csv("data/processed/masld_kidney.csv")
  outdir <- "outputs/masld_kidney"
}

estimate <- function(w, x) {
  w <- w / sum(w)
  y <- x$lsm_ge8
  high <- x$safe >= 100
  q <- sum(w * high)
  # Pool tied FIB-4 values before allocating the boundary fraction.
  group <- match(x$fib4, sort(unique(x$fib4), decreasing = TRUE))
  mass <- as.vector(rowsum(w, group))
  fraction <- pmin(1, pmax(0, (q - cumsum(mass) + mass) / pmax(mass, 1e-30)))
  safe <- sum(w * high * y)
  fib <- sum(w * fraction[group] * y)
  c(selected_pct = 100*q, coverage_pct = 100*safe/sum(w*y),
    safe_per1000 = 1000*safe, fib4_per1000 = 1000*fib, delta = 1000*(safe-fib))
}

set.seed(20261026)
results <- lapply(unique(as.character(d$period)), function(p) {
  x <- subset(d, period == p & analysis_universe == 1)
  design <- svydesign(id=~SDMVPSU, strata=~SDMVSTRA, weights=~analysis_weight, data=x, nest=TRUE)
  rd <- as.svrepdesign(design, type="bootstrap", replicates=1000, mse=TRUE)
  a <- subset(rd, base_masld == 1 & kidney_abnormal == 1 & !is.na(safe) &
              RIDAGEYR >= 65 & !is.na(fib4) & fib4 >= 1.3 & fib4 < 2)
  v <- a$variables
  z <- estimate(weights(a, "sampling"), v)
  r <- apply(weights(a, "analysis"), 2, function(w) estimate(w, v)["delta"])
  stopifnot(length(r) == 1000, all(is.finite(r)))
  df <- degf(a)
  se <- sqrt(a$scale * sum(a$rscales * (r - z["delta"])^2))
  ci <- z["delta"] + c(-1, 1) * qt(.975, df) * se
  data.frame(period=p, n=nrow(v), events=sum(v$lsm_ge8), t(z), se=se,
             lower=ci[1], upper=ci[2], df=df, replicates=length(r))
})
write.csv(do.call(rbind, results), file.path(outdir, "band_capacity.csv"), row.names=FALSE)

# Paired point estimates in adults aged 35 years or older
eligible <- subset(d, analysis_universe == 1 & base_masld == 1 & kidney_abnormal == 1 &
                   RIDAGEYR >= 35 & !is.na(safe) & !is.na(fib4))
age35 <- lapply(split(eligible, eligible$period), function(x) {
  change <- as.numeric(x$safe >= 0) - as.numeric(x$fib4 >= 1.3)
  data.frame(period=x$period[1], n=nrow(x),
             assessments=1000*weighted.mean(change, x$analysis_weight),
             detections=1000*weighted.mean(change*x$lsm_ge8, x$analysis_weight))
})
write.csv(do.call(rbind, age35), file.path(outdir, "paired_age35.csv"), row.names=FALSE)
