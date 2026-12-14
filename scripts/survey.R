options(survey.lonely.psu = "adjust")

root <- normalizePath(".", winslash = "/")
.libPaths(c(file.path(root, ".r_libs"), .libPaths()))
suppressPackageStartupMessages(library(survey))

input <- file.path(root, "data", "processed", "masld_kidney.csv")
outdir <- file.path(root, "outputs", "masld_kidney")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
d <- read.csv(input, stringsAsFactors = FALSE, check.names = FALSE)
d$period <- factor(d$period, levels = c("2017-March 2020", "August 2021-August 2023"))

make_design <- function(period_name) {
  x <- d[d$period == period_name & d$analysis_universe == 1 &
           !is.na(d$analysis_weight) & d$analysis_weight > 0, ]
  svydesign(ids = ~SDMVPSU, strata = ~SDMVSTRA, weights = ~analysis_weight,
            nest = TRUE, data = x)
}

designs <- list(
  "2017-March 2020" = make_design("2017-March 2020"),
  "August 2021-August 2023" = make_design("August 2021-August 2023")
)

crit_t <- function(design) qt(0.975, max(1, degf(design)))
clamp01 <- function(x) pmax(0, pmin(1, x))

welch_df <- function(se1, se2, df1, df2) {
  num <- (se1^2 + se2^2)^2
  den <- se1^4 / pmax(1, df1) + se2^4 / pmax(1, df2)
  ifelse(den > 0, num / den, pmax(1, pmin(df1, df2)))
}

binary_estimate <- function(design, variable, label, period, subgroup) {
  keep <- !is.na(design$variables[[variable]])
  ds <- design[keep, ]
  y <- ds$variables[[variable]]
  if (length(y) == 0) return(NULL)
  est <- svymean(as.formula(paste0("~", variable)), ds, na.rm = TRUE)
  value <- as.numeric(coef(est)[1]); se <- as.numeric(SE(est)[1]); cr <- crit_t(ds)
  data.frame(period = period, subgroup = subgroup, outcome = label,
             n = length(y), events = sum(y == 1), estimate = value, se = se,
             ci_low = clamp01(value - cr * se), ci_high = clamp01(value + cr * se),
             design_df = degf(ds), stringsAsFactors = FALSE)
}

contrast_row <- function(cells, expression, metric, ds, scale = 1) {
  z <- svycontrast(cells, expression)
  value <- as.numeric(coef(z)) * scale
  se <- as.numeric(SE(z)) * scale
  cr <- crit_t(ds)
  low <- value - cr * se; high <- value + cr * se
  probability_metrics <- c("Sensitivity", "Specificity", "PPV", "NPV",
                           "Secondary-assessment rate", "Missed-case fraction",
                           "Futile-assessment fraction")
  per1000_metrics <- c("Secondary assessments per 1000", "Missed cases per 1000",
                       "Detected cases per 1000", "Futile assessments per 1000")
  if (metric %in% probability_metrics) { low <- clamp01(low); high <- clamp01(high) }
  if (metric %in% per1000_metrics) { low <- pmax(0, low); high <- pmin(1000, high) }
  if (metric == "Assessments per detected case") low <- pmax(0, low)
  data.frame(metric = metric, estimate = value, se = se,
             ci_low = low, ci_high = high,
             stringsAsFactors = FALSE)
}

weighted_auc <- function(design, score_var, outcome_var) {
  keep <- !is.na(design$variables[[score_var]]) & !is.na(design$variables[[outcome_var]])
  ds <- design[keep, ]
  x <- ds$variables
  score <- x[[score_var]]; y <- as.integer(x[[outcome_var]])
  w <- as.numeric(weights(ds, type = "sampling"))
  pos <- which(y == 1); neg <- which(y == 0)
  if (length(pos) < 2 || length(neg) < 2) {
    return(data.frame(auc = NA, se = NA, ci_low = NA, ci_high = NA,
                      n = length(y), events = length(pos), design_df = degf(ds)))
  }
  cmp <- outer(score[pos], score[neg], ">") + 0.5 * outer(score[pos], score[neg], "==")
  h_pos <- as.numeric(cmp %*% w[neg] / sum(w[neg]))
  h_neg <- as.numeric(t(cmp) %*% w[pos] / sum(w[pos]))
  auc <- sum(w[pos] * h_pos) / sum(w[pos])
  prevalence <- sum(w[pos]) / sum(w)
  phi <- numeric(length(y))
  phi[pos] <- (h_pos - auc) / prevalence
  phi[neg] <- (h_neg - auc) / (1 - prevalence)
  ds$variables$auc_phi <- phi
  phi_est <- svymean(~auc_phi, ds)
  se <- as.numeric(SE(phi_est)[1])
  cr <- crit_t(ds)
  data.frame(auc = auc, se = se, ci_low = clamp01(auc - cr * se),
             ci_high = clamp01(auc + cr * se), n = length(y),
             events = length(pos), design_df = degf(ds))
}

auc_components <- function(ds, score_var, outcome_var) {
  score <- ds$variables[[score_var]]
  y <- as.integer(ds$variables[[outcome_var]])
  w <- as.numeric(weights(ds, type = "sampling"))
  pos <- which(y == 1); neg <- which(y == 0)
  cmp <- outer(score[pos], score[neg], ">") + 0.5 * outer(score[pos], score[neg], "==")
  h_pos <- as.numeric(cmp %*% w[neg] / sum(w[neg]))
  h_neg <- as.numeric(t(cmp) %*% w[pos] / sum(w[pos]))
  auc <- sum(w[pos] * h_pos) / sum(w[pos])
  prevalence <- sum(w[pos]) / sum(w)
  phi <- numeric(length(y))
  phi[pos] <- (h_pos - auc) / prevalence
  phi[neg] <- (h_neg - auc) / (1 - prevalence)
  list(auc = auc, phi = phi)
}

paired_auc_comparison <- function(design, reference_score, alternative_score, outcome_var,
                                  reference_label, alternative_label, outcome_label,
                                  period, subgroup) {
  keep <- !is.na(design$variables[[reference_score]]) &
    !is.na(design$variables[[alternative_score]]) &
    !is.na(design$variables[[outcome_var]])
  ds <- design[keep, ]
  y <- ds$variables[[outcome_var]]
  if (sum(y == 1) < 2 || sum(y == 0) < 2) return(NULL)
  ref <- auc_components(ds, reference_score, outcome_var)
  alt <- auc_components(ds, alternative_score, outcome_var)
  ds$variables$phi_difference <- alt$phi - ref$phi
  se <- as.numeric(SE(svymean(~phi_difference, ds))[1])
  difference <- alt$auc - ref$auc; cr <- crit_t(ds)
  data.frame(period = period, subgroup = subgroup, outcome = outcome_label,
             reference = reference_label, alternative = alternative_label,
             n = nrow(ds$variables), events = sum(y == 1),
             auc_reference = ref$auc, auc_alternative = alt$auc,
             difference = difference, se = se,
             ci_low = difference - cr * se, ci_high = difference + cr * se,
             p_value = 2 * pt(abs(difference / se), df = max(1, degf(ds)), lower.tail = FALSE),
             design_df = degf(ds), stringsAsFactors = FALSE)
}

paired_strategy_comparison <- function(design, reference_var, alternative_var, outcome_var,
                                       reference_label, alternative_label, outcome_label,
                                       period, subgroup) {
  keep <- !is.na(design$variables[[reference_var]]) &
    !is.na(design$variables[[alternative_var]]) &
    !is.na(design$variables[[outcome_var]])
  ds <- design[keep, ]
  y <- as.integer(ds$variables[[outcome_var]])
  ref <- as.integer(ds$variables[[reference_var]])
  alt <- as.integer(ds$variables[[alternative_var]])
  ds$variables$screen_diff <- alt - ref
  ds$variables$missed_diff <- y * (ref - alt)
  all_screen <- svymean(~screen_diff, ds)
  all_missed <- svymean(~missed_diff, ds)
  pos_ds <- ds[y == 1, ]
  pos_ds$variables$sensitivity_diff <- alt[y == 1] - ref[y == 1]
  sens <- svymean(~sensitivity_diff, pos_ds)
  make_row <- function(est, metric, scale = 1, design_for_df = ds) {
    value <- as.numeric(coef(est)[1]) * scale
    se <- as.numeric(SE(est)[1]) * scale; cr <- crit_t(design_for_df)
    data.frame(metric = metric, difference = value, se = se,
               ci_low = value - cr * se, ci_high = value + cr * se,
               p_value = 2 * pt(abs(value / se), df = max(1, degf(design_for_df)), lower.tail = FALSE))
  }
  rows <- rbind(
    make_row(all_screen, "Secondary-assessment rate difference"),
    make_row(all_screen, "Secondary assessments per 1000 difference", 1000),
    make_row(all_missed, "Missed cases per 1000 difference", 1000),
    make_row(sens, "Sensitivity difference", 1, pos_ds)
  )
  rows$period <- period; rows$subgroup <- subgroup; rows$outcome <- outcome_label
  rows$reference <- reference_label; rows$alternative <- alternative_label
  rows$n <- nrow(ds$variables); rows$events <- sum(y == 1)
  rows[, c("period", "subgroup", "outcome", "reference", "alternative", "metric",
           "n", "events", "difference", "se", "ci_low", "ci_high", "p_value")]
}

strategy_metrics <- function(design, strategy_var, outcome_var, strategy_label,
                             outcome_label, period, subgroup) {
  keep <- !is.na(design$variables[[strategy_var]]) & !is.na(design$variables[[outcome_var]])
  ds <- design[keep, ]
  x <- ds$variables
  y <- as.integer(x[[outcome_var]]); p <- as.integer(x[[strategy_var]])
  if (length(y) == 0 || sum(y == 1) == 0 || sum(y == 0) == 0) return(NULL)
  ds$variables$tp <- as.numeric(y == 1 & p == 1)
  ds$variables$fn <- as.numeric(y == 1 & p == 0)
  ds$variables$tn <- as.numeric(y == 0 & p == 0)
  ds$variables$fp <- as.numeric(y == 0 & p == 1)
  cells <- svymean(~tp + fn + tn + fp, ds)
  rows <- rbind(
    contrast_row(cells, quote(tp/(tp+fn)), "Sensitivity", ds),
    contrast_row(cells, quote(tn/(tn+fp)), "Specificity", ds),
    contrast_row(cells, quote(tp/(tp+fp)), "PPV", ds),
    contrast_row(cells, quote(tn/(tn+fn)), "NPV", ds),
    contrast_row(cells, quote(tp+fp), "Secondary-assessment rate", ds),
    contrast_row(cells, quote(fn/(tp+fn)), "Missed-case fraction", ds),
    contrast_row(cells, quote(fp/(tp+fp)), "Futile-assessment fraction", ds),
    contrast_row(cells, quote((tp+fp)*1000), "Secondary assessments per 1000", ds),
    contrast_row(cells, quote(fn*1000), "Missed cases per 1000", ds),
    contrast_row(cells, quote(tp*1000), "Detected cases per 1000", ds),
    contrast_row(cells, quote(fp*1000), "Futile assessments per 1000", ds),
    contrast_row(cells, quote((tp+fp)/tp), "Assessments per detected case", ds)
  )
  rows$period <- period; rows$subgroup <- subgroup
  rows$outcome <- outcome_label; rows$strategy <- strategy_label
  rows$n <- length(y); rows$events <- sum(y == 1); rows$screen_positive <- sum(p == 1)
  rows$design_df <- degf(ds)
  rows[, c("period", "subgroup", "outcome", "strategy", "metric", "n", "events",
           "screen_positive", "estimate", "se", "ci_low", "ci_high", "design_df")]
}

strategy_subgroup_interaction <- function(design, reference_var, alternative_var,
                                          outcome_var, alternative_label,
                                          outcome_label, period) {
  keep <- design$variables$base_masld == 1 &
    !is.na(design$variables$kidney_abnormal) &
    !is.na(design$variables[[reference_var]]) &
    !is.na(design$variables[[alternative_var]]) &
    !is.na(design$variables[[outcome_var]])
  ds <- design[which(keep %in% TRUE), ]
  y <- as.integer(ds$variables[[outcome_var]])
  ref <- as.integer(ds$variables[[reference_var]])
  alt <- as.integer(ds$variables[[alternative_var]])
  ds$variables$kidney_group <- as.numeric(ds$variables$kidney_abnormal == 1)
  ds$variables$screen_diff <- alt - ref
  ds$variables$missed_diff <- y * (ref - alt)

  fit_row <- function(dsub, variable, metric, scale = 1) {
    model <- svyglm(as.formula(paste0(variable, " ~ kidney_group")), design = dsub)
    beta <- as.numeric(coef(model)["kidney_group"]) * scale
    se <- as.numeric(SE(model)["kidney_group"]) * scale
    df <- max(1, degf(dsub)); cr <- qt(0.975, df)
    means <- sapply(0:1, function(k) {
      dk <- subset(dsub, kidney_group == k)
      as.numeric(coef(svymean(as.formula(paste0("~", variable)), dk))[1]) * scale
    })
    data.frame(
      period = period, outcome = outcome_label,
      reference = "FIB-4 fixed >=1.3", alternative = alternative_label,
      metric = metric, no_kidney_difference = means[1], kidney_difference = means[2],
      interaction_difference = beta, se = se,
      ci_low = beta - cr * se, ci_high = beta + cr * se,
      p_value = 2 * pt(abs(beta / se), df = df, lower.tail = FALSE),
      design_df = df, stringsAsFactors = FALSE
    )
  }

  positive_ds <- ds[y == 1, ]
  positive_ds$variables$sensitivity_diff <- alt[y == 1] - ref[y == 1]
  rbind(
    fit_row(ds, "screen_diff", "Secondary-assessment rate difference"),
    fit_row(ds, "missed_diff", "LSM-positive adults not referred per 1000 difference", 1000),
    fit_row(positive_ds, "sensitivity_diff", "Sensitivity difference")
  )
}

auc_subgroup_comparison <- function(design, score_var, outcome_var, score_label,
                                    outcome_label, period, reference_score = NULL) {
  needed <- c(score_var, outcome_var, "kidney_abnormal", "base_masld")
  if (!is.null(reference_score)) needed <- c(needed, reference_score)
  keep <- design$variables$base_masld == 1 & complete.cases(design$variables[, needed, drop = FALSE])
  ds <- design[which(keep %in% TRUE), ]
  group_results <- list(); group_if <- list()
  total_w <- sum(weights(ds, type = "sampling"))
  for (k in 0:1) {
    idx <- ds$variables$kidney_abnormal == k
    gd <- ds[idx, ]
    alt <- auc_components(gd, score_var, outcome_var)
    phi <- alt$phi
    estimate <- alt$auc
    if (!is.null(reference_score)) {
      ref <- auc_components(gd, reference_score, outcome_var)
      phi <- alt$phi - ref$phi
      estimate <- alt$auc - ref$auc
    }
    pg <- sum(weights(gd, type = "sampling")) / total_w
    full_if <- numeric(nrow(ds$variables)); full_if[idx] <- phi / pg
    group_results[[as.character(k)]] <- estimate
    group_if[[as.character(k)]] <- full_if
  }
  ds$variables$auc_group_difference_if <- group_if[["1"]] - group_if[["0"]]
  se <- as.numeric(SE(svymean(~auc_group_difference_if, ds))[1])
  difference <- group_results[["1"]] - group_results[["0"]]
  df <- max(1, degf(ds)); cr <- qt(0.975, df)
  data.frame(
    period = period, outcome = outcome_label, score = score_label,
    estimand = if (is.null(reference_score)) "AUC" else "AUC difference versus FIB-4",
    no_kidney_estimate = group_results[["0"]], kidney_estimate = group_results[["1"]],
    kidney_minus_no_kidney = difference, se = se,
    ci_low = difference - cr * se, ci_high = difference + cr * se,
    p_value = 2 * pt(abs(difference / se), df = df, lower.tail = FALSE),
    n = nrow(ds$variables), design_df = df, stringsAsFactors = FALSE
  )
}

strategies <- c(
  "FIB-4 fixed >=1.3" = "fib4_fixed_positive",
  "FIB-4 age-adjusted" = "fib4_age_positive",
  "SAFE >=0" = "safe_positive",
  "NFS fixed >=-1.455" = "nfs_fixed_positive",
  "NFS age-adjusted" = "nfs_age_positive",
  "APRI >=0.5" = "apri_positive"
)
scores <- c("FIB-4" = "fib4", "SAFE" = "safe", "NFS" = "nfs", "APRI" = "apri")
outcomes <- c("LSM >=8 kPa" = "lsm_ge8", "LSM >=12 kPa" = "lsm_ge12")
groups <- c("MASLD + kidney abnormality" = 1, "MASLD without kidney abnormality" = 0)

prevalence_rows <- list(); metric_rows <- list(); auc_rows <- list(); baseline_rows <- list()
paired_auc_rows <- list(); paired_strategy_rows <- list(); event_rows <- list()
for (period in names(designs)) {
  des <- designs[[period]]
  for (group_label in names(groups)) {
    kval <- groups[[group_label]]
    gd <- subset(des, base_masld == 1 & kidney_abnormal == kval)
    for (outcome_label in names(outcomes)) {
      ov <- outcomes[[outcome_label]]
      prevalence_rows[[length(prevalence_rows) + 1]] <- binary_estimate(
        gd, ov, outcome_label, period, group_label
      )
      for (strategy_label in names(strategies)) {
        metric_rows[[length(metric_rows) + 1]] <- strategy_metrics(
          gd, strategies[[strategy_label]], ov, strategy_label, outcome_label, period, group_label
        )
      }
      for (score_label in names(scores)) {
        a <- weighted_auc(gd, scores[[score_label]], ov)
        a$period <- period; a$subgroup <- group_label; a$outcome <- outcome_label; a$score <- score_label
        auc_rows[[length(auc_rows) + 1]] <- a[, c("period", "subgroup", "outcome", "score",
                                                  "n", "events", "auc", "se", "ci_low", "ci_high", "design_df")]
      }
      for (score_label in c("SAFE", "NFS", "APRI")) {
        paired_auc_rows[[length(paired_auc_rows) + 1]] <- paired_auc_comparison(
          gd, "fib4", scores[[score_label]], ov, "FIB-4", score_label,
          outcome_label, period, group_label
        )
      }
      for (strategy_label in c("FIB-4 age-adjusted", "SAFE >=0", "NFS age-adjusted")) {
        paired_strategy_rows[[length(paired_strategy_rows) + 1]] <- paired_strategy_comparison(
          gd, "fib4_fixed_positive", strategies[[strategy_label]], ov,
          "FIB-4 fixed >=1.3", strategy_label, outcome_label, period, group_label
        )
      }
    }

    # Compact weighted baseline description.
    vars <- c("RIDAGEYR", "female", "race_hispanic", "race_nh_white", "race_nh_black",
              "race_nh_asian", "race_other", "BMXBMI", "egfr_2021", "URDACT", "diabetes", "age65",
              "kidney_egfr_only", "kidney_acr_only", "kidney_both", "kidney_other_marker_missing", "LBXSASSI", "LBXSATSI",
              "LBXPLTSI", "LUXCAPM", "LUXSMED", "self_reported_chf")
    for (v in vars) {
      keep <- !is.na(gd$variables[[v]])
      vdes <- gd[keep, ]
      est <- svymean(as.formula(paste0("~", v)), vdes, na.rm = TRUE)
      value <- as.numeric(coef(est)[1]); se <- as.numeric(SE(est)[1]); cr <- crit_t(vdes)
      baseline_rows[[length(baseline_rows) + 1]] <- data.frame(
        period = period, subgroup = group_label, variable = v,
        n = sum(keep), estimate = value, se = se,
        ci_low = value - cr * se, ci_high = value + cr * se,
        stringsAsFactors = FALSE
      )
    }

    if (kval == 1) {
      event_design <- subset(gd, lsm_ge8 == 1)
      event_vars <- c("RIDAGEYR", "age65", "female", "BMXBMI", "diabetes", "egfr_2021",
                      "URDACT", "LBXSASSI", "LBXSATSI", "LBXPLTSI", "LUXCAPM", "LUXSMED")
      for (v in event_vars) {
        keep <- !is.na(event_design$variables[[v]])
        vdes <- event_design[keep, ]
        est <- svymean(as.formula(paste0("~", v)), vdes, na.rm = TRUE)
        value <- as.numeric(coef(est)[1]); se <- as.numeric(SE(est)[1]); cr <- crit_t(vdes)
        event_rows[[length(event_rows) + 1]] <- data.frame(
          period = period, variable = v, n = sum(keep), events = nrow(event_design$variables),
          estimate = value, se = se, ci_low = value - cr * se, ci_high = value + cr * se,
          design_df = degf(vdes), stringsAsFactors = FALSE
        )
      }
    }
  }
}

prevalence <- do.call(rbind, prevalence_rows)
metrics <- do.call(rbind, metric_rows)
aucs <- do.call(rbind, auc_rows)
baseline <- do.call(rbind, baseline_rows)
paired_auc <- do.call(rbind, paired_auc_rows)
paired_strategy <- do.call(rbind, paired_strategy_rows)
event_characteristics <- do.call(rbind, event_rows)
write.csv(prevalence, file.path(outdir, "weighted_outcome_prevalence.csv"), row.names = FALSE)
write.csv(metrics, file.path(outdir, "strategy_performance.csv"), row.names = FALSE)
write.csv(aucs, file.path(outdir, "weighted_auc.csv"), row.names = FALSE)
write.csv(baseline, file.path(outdir, "weighted_baseline.csv"), row.names = FALSE)
write.csv(paired_auc, file.path(outdir, "paired_auc_comparisons.csv"), row.names = FALSE)
write.csv(paired_strategy, file.path(outdir, "paired_strategy_tradeoffs.csv"), row.names = FALSE)
write.csv(event_characteristics, file.path(outdir, "lsm8_event_characteristics.csv"), row.names = FALSE)

weighted_quantile <- function(x, w, probs = c(0.25, 0.5, 0.75)) {
  keep <- is.finite(x) & is.finite(w) & w > 0
  x <- x[keep]; w <- w[keep]
  ord <- order(x); x <- x[ord]; w <- w[ord]
  cw <- cumsum(w) / sum(w)
  sapply(probs, function(p) x[which(cw >= p)[1]])
}
quantile_rows <- list()
for (period in names(designs)) {
  gd <- subset(designs[[period]], base_masld == 1 & kidney_abnormal == 1)
  for (v in c("URDACT", "fib4", "safe", "nfs", "apri")) {
    q <- weighted_quantile(gd$variables[[v]], as.numeric(weights(gd, type = "sampling")))
    quantile_rows[[length(quantile_rows) + 1]] <- data.frame(
      period = period, subgroup = "MASLD + kidney abnormality", variable = v,
      n = sum(!is.na(gd$variables[[v]])), q25 = q[1], median = q[2], q75 = q[3],
      stringsAsFactors = FALSE
    )
  }
}
write.csv(do.call(rbind, quantile_rows), file.path(outdir, "weighted_baseline_quantiles.csv"), row.names = FALSE)

# Effect modification by kidney-abnormality status for strategy changes relative to fixed FIB-4.
interaction_rows <- list()
for (period in names(designs)) {
  for (outcome_label in names(outcomes)) {
    for (strategy_label in c("FIB-4 age-adjusted", "SAFE >=0", "NFS age-adjusted")) {
      interaction_rows[[length(interaction_rows) + 1]] <- strategy_subgroup_interaction(
        designs[[period]], "fib4_fixed_positive", strategies[[strategy_label]],
        outcomes[[outcome_label]], strategy_label, outcome_label, period
      )
    }
  }
}
strategy_interactions <- do.call(rbind, interaction_rows)
write.csv(strategy_interactions, file.path(outdir, "kidney_strategy_interactions.csv"), row.names = FALSE)

auc_subgroup_rows <- list()
for (period in names(designs)) {
  for (outcome_label in names(outcomes)) {
    for (score_label in names(scores)) {
      auc_subgroup_rows[[length(auc_subgroup_rows) + 1]] <- auc_subgroup_comparison(
        designs[[period]], scores[[score_label]], outcomes[[outcome_label]],
        score_label, outcome_label, period
      )
    }
    for (score_label in c("SAFE", "NFS", "APRI")) {
      auc_subgroup_rows[[length(auc_subgroup_rows) + 1]] <- auc_subgroup_comparison(
        designs[[period]], scores[[score_label]], outcomes[[outcome_label]],
        score_label, outcome_label, period, reference_score = "fib4"
      )
    }
  }
}
auc_subgroup <- do.call(rbind, auc_subgroup_rows)
write.csv(auc_subgroup, file.path(outdir, "kidney_auc_subgroup_comparisons.csv"), row.names = FALSE)

# Age-stratified operating characteristics for the two FIB-4 policies.
age_rows <- list()
for (period in names(designs)) {
  gd <- subset(designs[[period]], base_masld == 1 & kidney_abnormal == 1)
  for (age_label in c("Age <65 years", "Age >=65 years")) {
    ad <- if (age_label == "Age <65 years") subset(gd, RIDAGEYR < 65) else subset(gd, RIDAGEYR >= 65)
    for (strategy_label in c("FIB-4 fixed >=1.3", "FIB-4 age-adjusted")) {
      z <- strategy_metrics(ad, strategies[[strategy_label]], "lsm_ge8", strategy_label,
                            "LSM >=8 kPa", period, age_label)
      if (!is.null(z)) age_rows[[length(age_rows) + 1]] <- z
    }
  }
}
age_stratified <- do.call(rbind, age_rows)
write.csv(age_stratified, file.path(outdir, "age_stratified_fib4.csv"), row.names = FALSE)

# Period contrast: post-period minus pre-period. Period designs are independent.
temporal <- merge(
  metrics[metrics$period == "2017-March 2020", ],
  metrics[metrics$period == "August 2021-August 2023", ],
  by = c("subgroup", "outcome", "strategy", "metric"), suffixes = c("_pre", "_post")
)
temporal$difference_post_minus_pre <- temporal$estimate_post - temporal$estimate_pre
temporal$se_difference <- sqrt(temporal$se_pre^2 + temporal$se_post^2)
temporal$df_difference <- welch_df(temporal$se_pre, temporal$se_post,
                                  temporal$design_df_pre, temporal$design_df_post)
temporal$critical_value <- qt(0.975, pmax(1, temporal$df_difference))
temporal$ci_low_difference <- temporal$difference_post_minus_pre - temporal$critical_value * temporal$se_difference
temporal$ci_high_difference <- temporal$difference_post_minus_pre + temporal$critical_value * temporal$se_difference
temporal$p_value_difference <- 2 * pt(abs(temporal$difference_post_minus_pre / temporal$se_difference),
                                     df = pmax(1, temporal$df_difference), lower.tail = FALSE)
write.csv(temporal, file.path(outdir, "temporal_validation_differences.csv"), row.names = FALSE)

temporal_auc <- merge(
  aucs[aucs$period == "2017-March 2020", ],
  aucs[aucs$period == "August 2021-August 2023", ],
  by = c("subgroup", "outcome", "score"), suffixes = c("_pre", "_post")
)
temporal_auc$difference_post_minus_pre <- temporal_auc$auc_post - temporal_auc$auc_pre
temporal_auc$se_difference <- sqrt(temporal_auc$se_pre^2 + temporal_auc$se_post^2)
temporal_auc$df_difference <- welch_df(temporal_auc$se_pre, temporal_auc$se_post,
                                      temporal_auc$design_df_pre, temporal_auc$design_df_post)
temporal_auc$critical_value <- qt(0.975, pmax(1, temporal_auc$df_difference))
temporal_auc$ci_low_difference <- temporal_auc$difference_post_minus_pre - temporal_auc$critical_value * temporal_auc$se_difference
temporal_auc$ci_high_difference <- temporal_auc$difference_post_minus_pre + temporal_auc$critical_value * temporal_auc$se_difference
temporal_auc$p_value_difference <- 2 * pt(abs(temporal_auc$difference_post_minus_pre / temporal_auc$se_difference),
                                         df = pmax(1, temporal_auc$df_difference), lower.tail = FALSE)
write.csv(temporal_auc, file.path(outdir, "temporal_auc_differences.csv"), row.names = FALSE)

# Later-minus-earlier differences in characteristics among LSM>=8-kPa participants.
event_pre <- event_characteristics[event_characteristics$period == "2017-March 2020", ]
event_post <- event_characteristics[event_characteristics$period == "August 2021-August 2023", ]
event_temporal <- merge(event_pre, event_post, by = "variable", suffixes = c("_pre", "_post"))
event_temporal$difference_post_minus_pre <- event_temporal$estimate_post - event_temporal$estimate_pre
event_temporal$se_difference <- sqrt(event_temporal$se_pre^2 + event_temporal$se_post^2)
event_temporal$df_difference <- welch_df(event_temporal$se_pre, event_temporal$se_post,
                                        event_temporal$design_df_pre, event_temporal$design_df_post)
event_temporal$critical_value <- qt(0.975, pmax(1, event_temporal$df_difference))
event_temporal$ci_low_difference <- event_temporal$difference_post_minus_pre - event_temporal$critical_value * event_temporal$se_difference
event_temporal$ci_high_difference <- event_temporal$difference_post_minus_pre + event_temporal$critical_value * event_temporal$se_difference
event_temporal$p_value_difference <- 2 * pt(abs(event_temporal$difference_post_minus_pre / event_temporal$se_difference),
                                           df = pmax(1, event_temporal$df_difference), lower.tail = FALSE)
write.csv(event_temporal, file.path(outdir, "lsm8_event_temporal_differences.csv"), row.names = FALSE)

# Workload/missed-case trade-off against the conventional fixed FIB-4 strategy.
trade_metrics <- metrics[metrics$metric %in% c("Secondary assessments per 1000", "Missed cases per 1000"), ]
reference <- trade_metrics[trade_metrics$strategy == "FIB-4 fixed >=1.3", ]
alternatives <- trade_metrics[trade_metrics$strategy != "FIB-4 fixed >=1.3", ]
tradeoff <- merge(alternatives, reference,
                  by = c("period", "subgroup", "outcome", "metric"),
                  suffixes = c("_alternative", "_reference"))
tradeoff$difference_vs_fixed_fib4 <- tradeoff$estimate_alternative - tradeoff$estimate_reference
tradeoff$se_difference_conservative <- sqrt(tradeoff$se_alternative^2 + tradeoff$se_reference^2)
tradeoff$ci_low_difference <- tradeoff$difference_vs_fixed_fib4 - 1.96 * tradeoff$se_difference_conservative
tradeoff$ci_high_difference <- tradeoff$difference_vs_fixed_fib4 + 1.96 * tradeoff$se_difference_conservative
write.csv(tradeoff, file.path(outdir, "clinical_tradeoffs.csv"), row.names = FALSE)

# Sensitivity analyses in the kidney-abnormality subgroup.
sensitivity_specs <- list(
  "Primary CAP>=248; strict kidney classification" = quote(base_masld == 1 & kidney_abnormal == 1),
  "CAP>=274" = quote(vcte_reliable == 1 & masld_274 == 1 & kidney_abnormal == 1),
  "CAP>=285" = quote(vcte_reliable == 1 & masld_285 == 1 & kidney_abnormal == 1),
  "Relaxed kidney classification" = quote(base_masld == 1 & kidney_abnormal_relaxed == 1),
  "UACR method-bridge classification" = quote(base_masld == 1 & kidney_abnormal_uacr_bridge == 1),
  "eGFR<60 component" = quote(base_masld == 1 & egfr_2021 < 60),
  "UACR>=30 component" = quote(base_masld == 1 & URDACT >= 30),
  "Exclude self-reported CHF" = quote(base_masld == 1 & kidney_abnormal == 1 & self_reported_chf == 0)
)
sensitivity_rows <- list()
for (period in names(designs)) {
  des <- designs[[period]]
  for (spec_label in names(sensitivity_specs)) {
    keep <- eval(sensitivity_specs[[spec_label]], des$variables)
    gd <- des[which(keep %in% TRUE), ]
    for (outcome_label in names(outcomes)) {
      ov <- outcomes[[outcome_label]]
      for (strategy_label in c("FIB-4 fixed >=1.3", "FIB-4 age-adjusted", "SAFE >=0")) {
        z <- strategy_metrics(gd, strategies[[strategy_label]], ov, strategy_label,
                              outcome_label, period, spec_label)
        if (!is.null(z)) sensitivity_rows[[length(sensitivity_rows) + 1]] <- z
      }
    }
  }
}
sensitivity <- do.call(rbind, sensitivity_rows)
write.csv(sensitivity, file.path(outdir, "sensitivity_analysis.csv"), row.names = FALSE)

# Quantify VCTE reliability selection among adults whose CAP still permitted MASLD classification.
vcte_selection_rows <- list(); vcte_flow_rows <- list()
for (period in names(designs)) {
  des <- designs[[period]]
  clinical_context <- with(des$variables, cmrf_any == 1 & masld_alcohol == 1 & no_active_viral == 1)
  context_design <- des[which(clinical_context %in% TRUE), ]
  vcte_flow_rows[[length(vcte_flow_rows) + 1]] <- data.frame(
    period = period,
    cardiometabolic_alcohol_viral_eligible = nrow(context_design$variables),
    cap_missing = sum(is.na(context_design$variables$LUXCAPM)),
    cap_defined_masld = sum(context_design$variables$masld_248 == 1, na.rm = TRUE),
    cap_defined_masld_unreliable_vcte = sum(context_design$variables$masld_248 == 1 & context_design$variables$vcte_reliable == 0, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
  md <- subset(des, masld_248 == 1)
  selection_vars <- c("RIDAGEYR", "age65", "female", "BMXBMI", "diabetes", "kidney_abnormal")
  for (status in c(0, 1)) {
    sd <- subset(md, vcte_reliable == status)
    for (v in selection_vars) {
      keep <- !is.na(sd$variables[[v]])
      vd <- sd[keep, ]
      if (nrow(vd$variables) == 0) next
      est <- svymean(as.formula(paste0("~", v)), vd, na.rm = TRUE)
      value <- as.numeric(coef(est)[1]); se <- as.numeric(SE(est)[1]); cr <- crit_t(vd)
      vcte_selection_rows[[length(vcte_selection_rows) + 1]] <- data.frame(
        period = period, reliable_vcte = status, variable = v, n = sum(keep),
        estimate = value, se = se, ci_low = value - cr * se, ci_high = value + cr * se,
        design_df = degf(vd), stringsAsFactors = FALSE
      )
    }
  }
}
write.csv(do.call(rbind, vcte_flow_rows), file.path(outdir, "vcte_selection_flow.csv"), row.names = FALSE)
write.csv(do.call(rbind, vcte_selection_rows), file.path(outdir, "vcte_selection_characteristics.csv"), row.names = FALSE)

qc <- data.frame(
  period = names(designs),
  design_df = sapply(designs, degf),
  adult_weighted_universe_n = sapply(designs, function(x) nrow(x$variables)),
  strata = sapply(designs, function(x) length(unique(x$variables$SDMVSTRA))),
  psu_pairs = sapply(designs, function(x) nrow(unique(x$variables[c("SDMVSTRA", "SDMVPSU")]))),
  row.names = NULL
)
write.csv(qc, file.path(outdir, "survey_qc.csv"), row.names = FALSE)

cat("Analysis complete\n")
print(qc)

