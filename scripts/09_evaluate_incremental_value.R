# 09_evaluate_incremental_value.R
# Rigorous out-of-fold (OOF) evaluation of incremental prognostic value of
# external transcriptomic signatures on top of official IPSS-M across:
#   1. Shiozawa 2017 BMMNC94 (Primary: non-overlapping n=87 & pure MDS non-overlapping n=68; LFS & OS)
#   2. Gerstung 2015 x GSE19429 CD34+ (Primary: non-overlapping n=87 & pure MDS non-overlapping n=81; OS & LFS)
#
# Metrics:
#   - Adjusted HR (per 1 SD), LRT p-value, BH-FDR q-value
#   - Apparent & Strictly Out-of-Fold (20x5-fold repeated stratified CV) C-index & Delta C-index
#   - Paired bootstrap 95% CI for OOF Delta C-index
#   - 2-year & 3-year time-dependent AUC (timeROC)
#   - 2-year & 3-year IPCW Continuous NRI (cNRI) & IDI (Pencina/Uno estimator)
#   - Nested CV Ridge Cox (IPSS-M unpenalized + penalized multi-signature transcriptome)
#   - Lower-Risk IPSS-M subgroup re-stratification (Very Low / Low / Moderate Low)

suppressPackageStartupMessages({
  library(survival)
  library(glmnet)
  library(timeROC)
})

set.seed(20261210)
res_dir <- "results/prototype_validation"
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------------------------
# Helper functions: Stratified folds, OOF Cox LP, IPCW Survival Prob, cNRI & IDI
# ------------------------------------------------------------------------------
make_stratified_folds <- function(status, K = 5, seed = 1) {
  set.seed(seed)
  folds <- integer(length(status))
  for (lv in unique(status)) {
    idx <- which(status == lv)
    idx <- sample(idx)
    folds[idx] <- rep(seq_len(K), length.out = length(idx))
  }
  folds
}

harrell_c <- function(time, status, risk) {
  ok <- is.finite(time) & is.finite(status) & is.finite(risk) & time > 0
  if (sum(ok) < 10 || sum(status[ok] == 1) < 3) return(NA_real_)
  as.numeric(concordance(Surv(time[ok], status[ok]) ~ risk[ok], reverse = TRUE)$concordance)
}

# Breslow baseline cumulative hazard at landmark t0 from a fitted coxph object
predict_event_prob_t0 <- function(fit, newdata, t0) {
  bh <- basehaz(fit, centered = FALSE)
  # H0(t0): step function
  idx <- which(bh$time <= t0)
  H0_t0 <- if (length(idx) == 0) 0 else bh$hazard[max(idx)]
  lp <- as.numeric(predict(fit, newdata = newdata, type = "lp", reference = "zero"))
  1 - exp(-H0_t0 * exp(lp))
}

# IPCW survival continuous NRI (cNRI) and IDI at landmark t0 (Pencina / Uno survival extension)
ipcw_nri_idi <- function(time, status, p_base, p_new, t0) {
  ok <- is.finite(time) & is.finite(status) & is.finite(p_base) & is.finite(p_new) & time > 0
  time <- time[ok]; status <- status[ok]; p_base <- p_base[ok]; p_new <- p_new[ok]
  if (length(time) < 20) return(c(cNRI = NA, NRI_ev = NA, NRI_nonev = NA, IDI = NA))

  # Kaplan-Meier censoring survival G(t) = P(C > t)
  sf_c <- survfit(Surv(time, 1 - status) ~ 1)
  get_G <- function(tt) {
    sapply(tt, function(x) {
      i <- which(sf_c$time <= x)
      g <- if (length(i) == 0) 1.0 else sf_c$surv[max(i)]
      max(g, 0.05) # stabilize extreme tail weights
    })
  }

  ev <- (time <= t0) & (status == 1)
  nonev <- (time > t0)
  if (sum(ev) < 5 || sum(nonev) < 5) return(c(cNRI = NA, NRI_ev = NA, NRI_nonev = NA, IDI = NA))

  w_ev <- ifelse(ev, 1 / get_G(time), 0)
  w_ne <- ifelse(nonev, 1 / get_G(rep(t0, length(time))), 0)

  dp <- p_new - p_base
  up <- as.numeric(dp > 1e-8)
  dn <- as.numeric(dp < -1e-8)

  nri_ev <- sum(w_ev * (up - dn)) / sum(w_ev)
  nri_ne <- sum(w_ne * (dn - up)) / sum(w_ne)
  cnri <- nri_ev + nri_ne

  idi_ev <- sum(w_ev * dp) / sum(w_ev)
  idi_ne <- sum(w_ne * dp) / sum(w_ne)
  idi <- idi_ev - idi_ne

  c(cNRI = cnri, NRI_ev = nri_ev, NRI_nonev = nri_ne, IDI = idi)
}

calc_tauc <- function(time, status, risk, t0) {
  ok <- is.finite(time) & is.finite(status) & is.finite(risk) & time > 0
  if (sum(ok) < 20 || sum(time[ok] <= t0 & status[ok] == 1) < 5 || sum(time[ok] > t0) < 5) return(NA_real_)
  tryCatch({
    tr <- timeROC(T = time[ok], delta = status[ok], marker = risk[ok], cause = 1, times = t0, iid = FALSE)
    as.numeric(tr$AUC[2])
  }, error = function(e) NA_real_)
}

# Paired bootstrap CI for Delta C-index
boot_delta_c <- function(time, status, r_base, r_new, B = 400, seed = 42) {
  set.seed(seed)
  n <- length(time)
  d0 <- harrell_c(time, status, r_new) - harrell_c(time, status, r_base)
  ds <- numeric(B)
  for (b in seq_len(B)) {
    ii <- sample.int(n, n, replace = TRUE)
    ds[b] <- harrell_c(time[ii], status[ii], r_new[ii]) - harrell_c(time[ii], status[ii], r_base[ii])
  }
  ds <- ds[is.finite(ds)]
  ci <- quantile(ds, c(0.025, 0.975), na.rm = TRUE)
  pval <- 2 * min(mean(ds <= 0), mean(ds >= 0))
  c(delta = d0, ci_lo = as.numeric(ci[1]), ci_hi = as.numeric(ci[2]), p_boot = pval)
}

# Repeated K-fold OOF evaluation for adding 1 prespecified variable to IPSS-M
eval_single_addon <- function(df, time_col, status_col, base_col, addon_col, R = 20, K = 5) {
  ok <- is.finite(df[[time_col]]) & is.finite(df[[status_col]]) & df[[time_col]] > 0 &
        is.finite(df[[base_col]]) & is.finite(df[[addon_col]])
  d <- df[ok, c(time_col, status_col, base_col, addon_col), drop = FALSE]
  colnames(d) <- c("time", "status", "ipssm", "tx")
  d$tx <- as.numeric(scale(d$tx)) # standardize within analysis cohort for interpretable HR per SD

  # Full-sample Cox & LRT
  f0 <- coxph(Surv(time, status) ~ ipssm, data = d)
  f1 <- coxph(Surv(time, status) ~ ipssm + tx, data = d)
  an <- anova(f0, f1)
  lrt_p <- as.numeric(an[2, 4])
  s1 <- summary(f1)
  hr <- s1$conf.int["tx", "exp(coef)"]
  hr_lo <- s1$conf.int["tx", "lower .95"]
  hr_hi <- s1$conf.int["tx", "upper .95"]
  wald_p <- s1$coefficients["tx", "Pr(>|z|)"]

  c_base_app <- harrell_c(d$time, d$status, d$ipssm)
  c_new_app <- harrell_c(d$time, d$status, predict(f1, type = "lp"))

  # Repeated K-fold OOF linear predictor & 2y/3y predicted risk
  n <- nrow(d)
  oof_lp1_mat <- matrix(NA_real_, nrow = n, ncol = R)
  oof_lp0_mat <- matrix(NA_real_, nrow = n, ncol = R)
  oof_p0_2y <- matrix(NA_real_, nrow = n, ncol = R)
  oof_p1_2y <- matrix(NA_real_, nrow = n, ncol = R)
  oof_p0_3y <- matrix(NA_real_, nrow = n, ncol = R)
  oof_p1_3y <- matrix(NA_real_, nrow = n, ncol = R)
  oof_dc_rep <- numeric(R)

  for (r in seq_len(R)) {
    folds <- make_stratified_folds(d$status, K = K, seed = 1000 + r)
    lp0 <- numeric(n); lp1 <- numeric(n)
    p0_2 <- numeric(n); p1_2 <- numeric(n)
    p0_3 <- numeric(n); p1_3 <- numeric(n)
    for (k in seq_len(K)) {
      tr <- folds != k; te <- folds == k
      # Re-standardize tx strictly on training fold to prevent any leakage!
      mu <- mean(d$tx[tr]); sdv <- sd(d$tx[tr]); if (sdv == 0) sdv <- 1
      d_tr <- d[tr, ]; d_tr$tx <- (d_tr$tx - mu) / sdv
      d_te <- d[te, ]; d_te$tx <- (d_te$tx - mu) / sdv
      m0 <- coxph(Surv(time, status) ~ ipssm, data = d_tr)
      m1 <- coxph(Surv(time, status) ~ ipssm + tx, data = d_tr)
      lp0[te] <- as.numeric(predict(m0, newdata = d_te, type = "lp", reference = "zero"))
      lp1[te] <- as.numeric(predict(m1, newdata = d_te, type = "lp", reference = "zero"))
      p0_2[te] <- predict_event_prob_t0(m0, d_te, 2.0)
      p1_2[te] <- predict_event_prob_t0(m1, d_te, 2.0)
      p0_3[te] <- predict_event_prob_t0(m0, d_te, 3.0)
      p1_3[te] <- predict_event_prob_t0(m1, d_te, 3.0)
    }
    oof_lp0_mat[, r] <- lp0; oof_lp1_mat[, r] <- lp1
    oof_p0_2y[, r] <- p0_2; oof_p1_2y[, r] <- p1_2
    oof_p0_3y[, r] <- p0_3; oof_p1_3y[, r] <- p1_3
    oof_dc_rep[r] <- harrell_c(d$time, d$status, lp1) - harrell_c(d$time, d$status, lp0)
  }

  # Averaged OOF predictions across repeats
  lp0_avg <- rowMeans(oof_lp0_mat)
  lp1_avg <- rowMeans(oof_lp1_mat)
  c_oof_base <- harrell_c(d$time, d$status, lp0_avg)
  c_oof_new <- harrell_c(d$time, d$status, lp1_avg)
  bt <- boot_delta_c(d$time, d$status, lp0_avg, lp1_avg, B = 400, seed = 77)

  nri2 <- ipcw_nri_idi(d$time, d$status, rowMeans(oof_p0_2y), rowMeans(oof_p1_2y), 2.0)
  nri3 <- ipcw_nri_idi(d$time, d$status, rowMeans(oof_p0_3y), rowMeans(oof_p1_3y), 3.0)
  auc2_0 <- calc_tauc(d$time, d$status, lp0_avg, 2.0)
  auc2_1 <- calc_tauc(d$time, d$status, lp1_avg, 2.0)
  auc3_0 <- calc_tauc(d$time, d$status, lp0_avg, 3.0)
  auc3_1 <- calc_tauc(d$time, d$status, lp1_avg, 3.0)

  data.frame(
    feature = addon_col,
    n = n,
    events = sum(d$status == 1),
    adj_HR = round(hr, 3),
    HR_lo95 = round(hr_lo, 3),
    HR_hi95 = round(hr_hi, 3),
    wald_p = signif(wald_p, 3),
    LRT_p = signif(lrt_p, 3),
    C_base = round(c_base_app, 4),
    C_app_new = round(c_new_app, 4),
    dC_app = round(c_new_app - c_base_app, 4),
    C_oof_base = round(c_oof_base, 4),
    C_oof_new = round(c_oof_new, 4),
    dC_oof = round(c_oof_new - c_oof_base, 4),
    dC_oof_mean_rep = round(mean(oof_dc_rep), 4),
    dC_oof_ci_lo = round(bt["ci_lo"], 4),
    dC_oof_ci_hi = round(bt["ci_hi"], 4),
    dC_boot_p = signif(bt["p_boot"], 3),
    tAUC2_base = round(auc2_0, 4),
    tAUC2_oof = round(auc2_1, 4),
    tAUC3_base = round(auc3_0, 4),
    tAUC3_oof = round(auc3_1, 4),
    cNRI_2y = round(nri2["cNRI"], 3),
    IDI_2y = round(nri2["IDI"], 4),
    cNRI_3y = round(nri3["cNRI"], 3),
    IDI_3y = round(nri3["IDI"], 4),
    stringsAsFactors = FALSE
  )
}

# Nested repeated K-fold CV for Multi-Signature Ridge Cox (IPSS-M unpenalized, tx penalized)
eval_multifeature_ridge <- function(df, time_col, status_col, base_col, tx_cols, model_label, alpha_val = 0, R = 10, K = 5) {
  cols_need <- c(time_col, status_col, base_col, tx_cols)
  ok <- complete.cases(df[, cols_need]) & df[[time_col]] > 0
  d <- df[ok, cols_need, drop = FALSE]
  time <- d[[time_col]]; status <- d[[status_col]]; ipssm <- d[[base_col]]
  X_tx <- as.matrix(d[, tx_cols, drop = FALSE])
  n <- nrow(d); p <- ncol(X_tx)

  oof_lp0_mat <- matrix(NA_real_, n, R)
  oof_lp1_mat <- matrix(NA_real_, n, R)
  oof_p0_2y <- matrix(NA_real_, n, R); oof_p1_2y <- matrix(NA_real_, n, R)
  oof_p0_3y <- matrix(NA_real_, n, R); oof_p1_3y <- matrix(NA_real_, n, R)
  rep_dc <- numeric(R)

  for (r in seq_len(R)) {
    folds <- make_stratified_folds(status, K = K, seed = 5000 + r)
    lp0 <- numeric(n); lp1 <- numeric(n)
    p0_2 <- numeric(n); p1_2 <- numeric(n)
    p0_3 <- numeric(n); p1_3 <- numeric(n)
    for (k in seq_len(K)) {
      tr <- folds != k; te <- folds == k
      # Scale tx strictly on train fold
      mu <- colMeans(X_tx[tr, , drop = FALSE])
      sdv <- apply(X_tx[tr, , drop = FALSE], 2, sd)
      sdv[sdv == 0 | !is.finite(sdv)] <- 1
      X_tr_tx <- scale(X_tx[tr, , drop = FALSE], center = mu, scale = sdv)
      X_te_tx <- scale(X_tx[te, , drop = FALSE], center = mu, scale = sdv)

      # Baseline Cox
      m0 <- coxph(Surv(time[tr], status[tr]) ~ ipssm_v, data = data.frame(ipssm_v = ipssm[tr]))
      lp0[te] <- as.numeric(predict(m0, newdata = data.frame(ipssm_v = ipssm[te]), type = "lp", reference = "zero"))
      p0_2[te] <- predict_event_prob_t0(m0, data.frame(ipssm_v = ipssm[te]), 2.0)
      p0_3[te] <- predict_event_prob_t0(m0, data.frame(ipssm_v = ipssm[te]), 3.0)

      # Penalized Cox with IPSS-M unpenalized (penalty.factor = 0 for col 1, 1 for tx)
      X_tr_all <- cbind(ipssm = ipssm[tr], X_tr_tx)
      X_te_all <- cbind(ipssm = ipssm[te], X_te_tx)
      pf <- c(0, rep(1, p))
      set.seed(8000 + r * 10 + k)
      cvfit <- tryCatch(
        cv.glmnet(X_tr_all, Surv(time[tr], status[tr]), family = "cox", alpha = alpha_val,
                  penalty.factor = pf, nfolds = 5, standardize = FALSE),
        error = function(e) NULL
      )
      if (!is.null(cvfit)) {
        # Use lambda.1se (conservative anti-overfitting) and also record lambda.min? Let's use lambda.min with strong ridge (alpha=0)
        lam <- cvfit$lambda.min
        lp1_tr <- as.numeric(predict(cvfit, newx = X_tr_all, s = lam, type = "link"))
        lp1_te <- as.numeric(predict(cvfit, newx = X_te_all, s = lam, type = "link"))
        lp1[te] <- lp1_te
        # Calibrate baseline hazard on train fold via offset Cox
        cal <- coxph(Surv(time[tr], status[tr]) ~ offset(lp1_tr))
        bh <- basehaz(cal, centered = FALSE)
        H2 <- if (any(bh$time <= 2.0)) bh$hazard[max(which(bh$time <= 2.0))] else 0
        H3 <- if (any(bh$time <= 3.0)) bh$hazard[max(which(bh$time <= 3.0))] else 0
        p1_2[te] <- 1 - exp(-H2 * exp(lp1_te))
        p1_3[te] <- 1 - exp(-H3 * exp(lp1_te))
      } else {
        lp1[te] <- lp0[te]; p1_2[te] <- p0_2[te]; p1_3[te] <- p0_3[te]
      }
    }
    oof_lp0_mat[, r] <- lp0; oof_lp1_mat[, r] <- lp1
    oof_p0_2y[, r] <- p0_2; oof_p1_2y[, r] <- p1_2
    oof_p0_3y[, r] <- p0_3; oof_p1_3y[, r] <- p1_3
    rep_dc[r] <- harrell_c(time, status, lp1) - harrell_c(time, status, lp0)
  }

  lp0_avg <- rowMeans(oof_lp0_mat)
  lp1_avg <- rowMeans(oof_lp1_mat)
  c0 <- harrell_c(time, status, lp0_avg)
  c1 <- harrell_c(time, status, lp1_avg)
  bt <- boot_delta_c(time, status, lp0_avg, lp1_avg, B = 400, seed = 99)
  nri2 <- ipcw_nri_idi(time, status, rowMeans(oof_p0_2y), rowMeans(oof_p1_2y), 2.0)
  nri3 <- ipcw_nri_idi(time, status, rowMeans(oof_p0_3y), rowMeans(oof_p1_3y), 3.0)

  list(
    summary = data.frame(
      model = model_label,
      n = n,
      events = sum(status == 1),
      p_tx = p,
      C_oof_base = round(c0, 4),
      C_oof_new = round(c1, 4),
      dC_oof = round(c1 - c0, 4),
      dC_oof_mean_rep = round(mean(rep_dc), 4),
      dC_ci_lo = round(bt["ci_lo"], 4),
      dC_ci_hi = round(bt["ci_hi"], 4),
      dC_boot_p = signif(bt["p_boot"], 3),
      tAUC2_base = round(calc_tauc(time, status, lp0_avg, 2.0), 4),
      tAUC2_oof = round(calc_tauc(time, status, lp1_avg, 2.0), 4),
      tAUC3_base = round(calc_tauc(time, status, lp0_avg, 3.0), 4),
      tAUC3_oof = round(calc_tauc(time, status, lp1_avg, 3.0), 4),
      cNRI_2y = round(nri2["cNRI"], 3),
      IDI_2y = round(nri2["IDI"], 4),
      cNRI_3y = round(nri3["cNRI"], 3),
      IDI_3y = round(nri3["IDI"], 4),
      stringsAsFactors = FALSE
    ),
    oof_df = data.frame(ID = df$ID[ok], time = time, status = status, ipssm = ipssm, lp_base = lp0_avg, lp_new = lp1_avg,
                        p0_2y = rowMeans(oof_p0_2y), p1_2y = rowMeans(oof_p1_2y),
                        p0_3y = rowMeans(oof_p0_3y), p1_3y = rowMeans(oof_p1_3y))
  )
}

# ==============================================================================
# LOAD DATASETS
# ==============================================================================
shio <- read.csv("data/processed/modeling/shiozawa_bmmnc94_multimodal.csv", stringsAsFactors = FALSE)
gerst <- read.csv("data/processed/modeling/gerstung_gse19429_91_multimodal.csv", stringsAsFactors = FALSE)
gerst124 <- read.csv("data/processed/ipssm_scored/gerstung_124_ipssm_scored.csv", stringsAsFactors = FALSE)

# ==============================================================================
# PART 0: BASELINE IPSS-M PERFORMANCE ACROSS SUBSETS & SCENARIOS
# ==============================================================================
cat("======================================================================\n")
cat("PART 0: OFFICIAL IPSS-M BASELINE PERFORMANCE (ALL SUBSETS & SCENARIOS)\n")
cat("======================================================================\n")
baseline_rows <- list()
add_base <- function(cohort, subset_lbl, df_sub, tcol, scol) {
  ok <- is.finite(df_sub[[tcol]]) & is.finite(df_sub[[scol]]) & df_sub[[tcol]] > 0 & is.finite(df_sub$IPSSMscore_mean)
  d <- df_sub[ok, ]
  c_m <- concordance(Surv(d[[tcol]], d[[scol]]) ~ d$IPSSMscore_mean, reverse = TRUE)
  c_b <- harrell_c(d[[tcol]], d[[scol]], d$IPSSMscore_best)
  c_w <- harrell_c(d[[tcol]], d[[scol]], d$IPSSMscore_worst)
  baseline_rows[[length(baseline_rows) + 1]] <<- data.frame(
    cohort = cohort, subset = subset_lbl, endpoint = gsub("_YEARS", "", tcol),
    n = nrow(d), events = sum(d[[scol]] == 1),
    C_mean = round(c_m$concordance, 4), SE = round(sqrt(c_m$var), 4),
    C_best = round(c_b, 4), C_worst = round(c_w, 4),
    tAUC_2y = round(calc_tauc(d[[tcol]], d[[scol]], d$IPSSMscore_mean, 2.0), 4),
    tAUC_3y = round(calc_tauc(d[[tcol]], d[[scol]], d$IPSSMscore_mean, 3.0), 4),
    stringsAsFactors = FALSE
  )
}

add_base("Shiozawa_BMMNC94", "All (n=94)", shio, "LFS_YEARS", "LFS_STATUS")
add_base("Shiozawa_BMMNC94", "Non-overlap (n=87)", shio[shio$is_ipssm_overlap == 0, ], "LFS_YEARS", "LFS_STATUS")
add_base("Shiozawa_BMMNC94", "Pure MDS (n=73)", shio[shio$is_pure_mds == 1, ], "LFS_YEARS", "LFS_STATUS")
add_base("Shiozawa_BMMNC94", "Pure MDS Non-overlap (n=68)", shio[shio$is_pure_mds == 1 & shio$is_ipssm_overlap == 0, ], "LFS_YEARS", "LFS_STATUS")
add_base("Shiozawa_BMMNC94", "Non-overlap (n=87)", shio[shio$is_ipssm_overlap == 0, ], "OS_YEARS", "OS_STATUS")
add_base("Shiozawa_BMMNC94", "Pure MDS Non-overlap (n=68)", shio[shio$is_pure_mds == 1 & shio$is_ipssm_overlap == 0, ], "OS_YEARS", "OS_STATUS")

add_base("Gerstung_All124", "All sequenced (n=124)", gerst124, "OS_YEARS", "OS_STATUS")
add_base("Gerstung_All124", "Pure MDS Non-overlap", gerst124[gerst124$is_pure_mds == 1 & gerst124$is_ipssm_overlap == 0, ], "OS_YEARS", "OS_STATUS")
add_base("Gerstung_CD34_91", "All w/ expr (n=91)", gerst, "OS_YEARS", "OS_STATUS")
add_base("Gerstung_CD34_91", "Non-overlap (n=87)", gerst[gerst$is_ipssm_overlap == 0, ], "OS_YEARS", "OS_STATUS")
add_base("Gerstung_CD34_91", "Pure MDS Non-overlap (n=81)", gerst[gerst$is_pure_mds == 1 & gerst$is_ipssm_overlap == 0, ], "OS_YEARS", "OS_STATUS")
add_base("Gerstung_CD34_91", "Pure MDS Non-overlap (n=81)", gerst[gerst$is_pure_mds == 1 & gerst$is_ipssm_overlap == 0, ], "LFS_YEARS", "LFS_STATUS")

base_df <- do.call(rbind, baseline_rows)
print(base_df)
write.csv(base_df, file.path(res_dir, "01_ipssm_baseline_performance.csv"), row.names = FALSE)

# ==============================================================================
# PART 1A: SHIOZAWA BMMNC94 PRESPECIFIED DOMAIN ADD-ONS (PRIMARY: NON-OVERLAP)
# ==============================================================================
shio_dom_vars <- c(
  "DOM_Aging_Inflam_PC1", "DOM_CellDecomp_PC1", "DOM_Immunity_All_PC1",
  "DOM_Tcell_Exhaustion", "DOM_Tcell_Effector_TIS", "DOM_Stem_Progenitor",
  "DOM_Mature_Myeloid", "DOM_Stem_minus_Myeloid", "DOM_Immunosenescence",
  "DOM_SASP", "DOM_Senescence", "DOM_Proliferation", "DOM_IED172",
  "TE_LINE_log2", "TE_LTR_log2", "TE_subfamily_PC1"
)

cat("\n======================================================================\n")
cat("PART 1A: SHIOZAWA BMMNC (NON-OVERLAP n=87 & PURE MDS NON-OV n=68) - LFS\n")
cat("======================================================================\n")
shio_no <- shio[shio$is_ipssm_overlap == 0, ]
shio_pure_no <- shio[shio$is_pure_mds == 1 & shio$is_ipssm_overlap == 0, ]

res_shio_lfs_no <- do.call(rbind, lapply(shio_dom_vars, function(v) eval_single_addon(shio_no, "LFS_YEARS", "LFS_STATUS", "IPSSMscore_mean", v)))
res_shio_lfs_no$FDR_q <- signif(p.adjust(res_shio_lfs_no$LRT_p, method = "BH"), 3)
res_shio_lfs_no <- res_shio_lfs_no[order(res_shio_lfs_no$LRT_p), ]
print(res_shio_lfs_no[, c("feature", "n", "events", "adj_HR", "LRT_p", "FDR_q", "C_oof_base", "C_oof_new", "dC_oof", "dC_oof_ci_lo", "dC_oof_ci_hi", "cNRI_2y", "cNRI_3y")])
write.csv(res_shio_lfs_no, file.path(res_dir, "02_shiozawa_nonov87_LFS_single_domains.csv"), row.names = FALSE)

res_shio_lfs_pure <- do.call(rbind, lapply(shio_dom_vars, function(v) eval_single_addon(shio_pure_no, "LFS_YEARS", "LFS_STATUS", "IPSSMscore_mean", v)))
res_shio_lfs_pure$FDR_q <- signif(p.adjust(res_shio_lfs_pure$LRT_p, method = "BH"), 3)
res_shio_lfs_pure <- res_shio_lfs_pure[order(res_shio_lfs_pure$LRT_p), ]
cat("\n--- Shiozawa PURE MDS NON-OVERLAP (n=68) - LFS ---\n")
print(res_shio_lfs_pure[, c("feature", "n", "events", "adj_HR", "LRT_p", "FDR_q", "C_oof_base", "C_oof_new", "dC_oof", "dC_oof_ci_lo", "dC_oof_ci_hi", "cNRI_2y", "cNRI_3y")])
write.csv(res_shio_lfs_pure, file.path(res_dir, "02b_shiozawa_pure_nonov68_LFS_single_domains.csv"), row.names = FALSE)

# Also OS for Shiozawa non-overlap (n=87) & pure non-overlap (n=68)
res_shio_os_no <- do.call(rbind, lapply(shio_dom_vars, function(v) eval_single_addon(shio_no, "OS_YEARS", "OS_STATUS", "IPSSMscore_mean", v)))
res_shio_os_no$FDR_q <- signif(p.adjust(res_shio_os_no$LRT_p, method = "BH"), 3)
res_shio_os_no <- res_shio_os_no[order(res_shio_os_no$LRT_p), ]
cat("\n--- Shiozawa NON-OVERLAP (n=87) - OS ---\n")
print(res_shio_os_no[, c("feature", "n", "events", "adj_HR", "LRT_p", "FDR_q", "C_oof_base", "C_oof_new", "dC_oof", "cNRI_2y", "cNRI_3y")])
write.csv(res_shio_os_no, file.path(res_dir, "02c_shiozawa_nonov87_OS_single_domains.csv"), row.names = FALSE)

# ==============================================================================
# PART 1B: GERSTUNG CD34+ 91 PRESPECIFIED SIGNATURES (PRIMARY: NON-OVERLAP)
# ==============================================================================
gerst_sig_vars <- c(
  "SIG_LSC17_fixed", "SIG_IMP_minus_EMK", "SIG_EMK_Erythroid_Mega",
  "SIG_IMP_Immature_Stem", "SIG_Myeloid_GMP", "SIG_Proliferation_CellCycle",
  "SIG_IFN_AntigenPres", "SIG_Inflam_NFkB_SASP", "SIG_Immune_Checkpoint_Exhaust",
  "SIG_Hypoxia_Glycolysis", "SIG_OxPhos_Mito", "SIG_DNA_Damage_TP53",
  "DOM_Karimi_Aging_PC1",
  grep("^KARIMI_SS_", colnames(gerst), value = TRUE)
)

cat("\n======================================================================\n")
cat("PART 1B: GERSTUNG CD34+ (NON-OVERLAP n=87 & PURE MDS NON-OV n=81) - OS\n")
cat("======================================================================\n")
gerst_no <- gerst[gerst$is_ipssm_overlap == 0, ]
gerst_pure_no <- gerst[gerst$is_pure_mds == 1 & gerst$is_ipssm_overlap == 0, ]

res_gerst_os_no <- do.call(rbind, lapply(gerst_sig_vars, function(v) eval_single_addon(gerst_no, "OS_YEARS", "OS_STATUS", "IPSSMscore_mean", v)))
res_gerst_os_no$FDR_q <- signif(p.adjust(res_gerst_os_no$LRT_p, method = "BH"), 3)
res_gerst_os_no <- res_gerst_os_no[order(res_gerst_os_no$LRT_p), ]
print(res_gerst_os_no[, c("feature", "n", "events", "adj_HR", "LRT_p", "FDR_q", "C_oof_base", "C_oof_new", "dC_oof", "dC_oof_ci_lo", "dC_oof_ci_hi", "cNRI_2y", "cNRI_3y")])
write.csv(res_gerst_os_no, file.path(res_dir, "03_gerstung_nonov87_OS_single_signatures.csv"), row.names = FALSE)

res_gerst_os_pure <- do.call(rbind, lapply(gerst_sig_vars, function(v) eval_single_addon(gerst_pure_no, "OS_YEARS", "OS_STATUS", "IPSSMscore_mean", v)))
res_gerst_os_pure$FDR_q <- signif(p.adjust(res_gerst_os_pure$LRT_p, method = "BH"), 3)
res_gerst_os_pure <- res_gerst_os_pure[order(res_gerst_os_pure$LRT_p), ]
cat("\n--- Gerstung PURE MDS NON-OVERLAP (n=81) - OS ---\n")
print(res_gerst_os_pure[, c("feature", "n", "events", "adj_HR", "LRT_p", "FDR_q", "C_oof_base", "C_oof_new", "dC_oof", "dC_oof_ci_lo", "dC_oof_ci_hi", "cNRI_2y", "cNRI_3y")])
write.csv(res_gerst_os_pure, file.path(res_dir, "03b_gerstung_pure_nonov81_OS_single_signatures.csv"), row.names = FALSE)

# Also LFS for Gerstung pure non-overlap
res_gerst_lfs_pure <- do.call(rbind, lapply(gerst_sig_vars, function(v) eval_single_addon(gerst_pure_no, "LFS_YEARS", "LFS_STATUS", "IPSSMscore_mean", v)))
res_gerst_lfs_pure$FDR_q <- signif(p.adjust(res_gerst_lfs_pure$LRT_p, method = "BH"), 3)
res_gerst_lfs_pure <- res_gerst_lfs_pure[order(res_gerst_lfs_pure$LRT_p), ]
write.csv(res_gerst_lfs_pure, file.path(res_dir, "03c_gerstung_pure_nonov81_LFS_single_signatures.csv"), row.names = FALSE)

# ==============================================================================
# PART 2: NESTED CV MULTI-FEATURE RIDGE COX MODELS (ANTI-OVERFITTING TEST)
# ==============================================================================
cat("\n======================================================================\n")
cat("PART 2: NESTED 10x5-FOLD CV MULTI-FEATURE RIDGE COX (IPSS-M UNPENALIZED)\n")
cat("======================================================================\n")
tx65_cols <- grep("^TX_", colnames(shio), value = TRUE)
gerst_12_cols <- c(
  "SIG_LSC17_fixed", "SIG_IMP_minus_EMK", "SIG_EMK_Erythroid_Mega",
  "SIG_IMP_Immature_Stem", "SIG_Myeloid_GMP", "SIG_Proliferation_CellCycle",
  "SIG_IFN_AntigenPres", "SIG_Inflam_NFkB_SASP", "SIG_Immune_Checkpoint_Exhaust",
  "SIG_Hypoxia_Glycolysis", "SIG_OxPhos_Mito", "SIG_DNA_Damage_TP53",
  "DOM_Karimi_Aging_PC1"
)

m_s_dom_lfs <- eval_multifeature_ridge(shio_no, "LFS_YEARS", "LFS_STATUS", "IPSSMscore_mean", shio_dom_vars, "Shiozawa_NonOv87_LFS: IPSSM + 16 Domain Ridge", alpha_val = 0)
m_s_tx65_lfs <- eval_multifeature_ridge(shio_no, "LFS_YEARS", "LFS_STATUS", "IPSSMscore_mean", tx65_cols, "Shiozawa_NonOv87_LFS: IPSSM + 65 TxSig Ridge", alpha_val = 0)
m_s_dom_pure <- eval_multifeature_ridge(shio_pure_no, "LFS_YEARS", "LFS_STATUS", "IPSSMscore_mean", shio_dom_vars, "Shiozawa_PureNonOv68_LFS: IPSSM + 16 Domain Ridge", alpha_val = 0)
m_s_dom_os <- eval_multifeature_ridge(shio_no, "OS_YEARS", "OS_STATUS", "IPSSMscore_mean", shio_dom_vars, "Shiozawa_NonOv87_OS: IPSSM + 16 Domain Ridge", alpha_val = 0)

m_g_12_os <- eval_multifeature_ridge(gerst_no, "OS_YEARS", "OS_STATUS", "IPSSMscore_mean", gerst_12_cols, "Gerstung_NonOv87_OS: IPSSM + 13 CD34Sig Ridge", alpha_val = 0)
m_g_12_pure <- eval_multifeature_ridge(gerst_pure_no, "OS_YEARS", "OS_STATUS", "IPSSMscore_mean", gerst_12_cols, "Gerstung_PureNonOv81_OS: IPSSM + 13 CD34Sig Ridge", alpha_val = 0)
m_g_12_lfs <- eval_multifeature_ridge(gerst_pure_no, "LFS_YEARS", "LFS_STATUS", "IPSSMscore_mean", gerst_12_cols, "Gerstung_PureNonOv81_LFS: IPSSM + 13 CD34Sig Ridge", alpha_val = 0)

multi_df <- rbind(
  m_s_dom_lfs$summary, m_s_tx65_lfs$summary, m_s_dom_pure$summary, m_s_dom_os$summary,
  m_g_12_os$summary, m_g_12_pure$summary, m_g_12_lfs$summary
)
print(multi_df)
write.csv(multi_df, file.path(res_dir, "04_nested_cv_multifeature_ridge.csv"), row.names = FALSE)

# Save OOF risk scores for plotting
write.csv(m_s_dom_lfs$oof_df, file.path(res_dir, "oof_shiozawa_nonov87_LFS_ridge.csv"), row.names = FALSE)
write.csv(m_g_12_os$oof_df, file.path(res_dir, "oof_gerstung_nonov87_OS_ridge.csv"), row.names = FALSE)

# ==============================================================================
# PART 3: LOWER-RISK IPSS-M SUBGROUP RE-STRATIFICATION SPOTLIGHT
# ==============================================================================
cat("\n======================================================================\n")
cat("PART 3: LOWER-RISK IPSS-M SUBGROUP (Very Low / Low / Moderate Low)\n")
cat("======================================================================\n")
lr_cats <- c("Very Low", "Low", "Moderate Low")

eval_lr_subgroup <- function(df, tcol, scol, vars, cohort_lbl) {
  d <- df[df$IPSSMcat_mean %in% lr_cats & is.finite(df[[tcol]]) & df[[tcol]] > 0, ]
  out <- lapply(vars, function(v) {
    x <- as.numeric(scale(d[[v]]))
    ok <- is.finite(x)
    dd <- d[ok, ]; xx <- x[ok]
    fit_u <- coxph(Surv(dd[[tcol]], dd[[scol]]) ~ xx)
    fit_a <- coxph(Surv(dd[[tcol]], dd[[scol]]) ~ dd$IPSSMscore_mean + xx)
    su <- summary(fit_u); sa <- summary(fit_a)
    # Median split log-rank p
    grp <- ifelse(xx >= median(xx), "High", "Low")
    lr <- survdiff(Surv(dd[[tcol]], dd[[scol]]) ~ grp)
    lr_p <- 1 - pchisq(lr$chisq, df = 1)
    data.frame(
      cohort = cohort_lbl, feature = v, n_LR = nrow(dd), events_LR = sum(dd[[scol]] == 1),
      uni_HR = round(su$conf.int[1, 1], 3), uni_p = signif(su$coefficients[1, 5], 3),
      adj_IPSSM_HR = round(sa$conf.int["xx", 1], 3), adj_IPSSM_p = signif(sa$coefficients["xx", 5], 3),
      C_IPSSM_in_LR = round(harrell_c(dd[[tcol]], dd[[scol]], dd$IPSSMscore_mean), 4),
      C_feat_in_LR = round(harrell_c(dd[[tcol]], dd[[scol]], sign(sa$coefficients["xx", 1]) * xx), 4),
      median_split_logrank_p = signif(lr_p, 3),
      stringsAsFactors = FALSE
    )
  })
  res <- do.call(rbind, out)
  res$FDR_q <- signif(p.adjust(res$adj_IPSSM_p, method = "BH"), 3)
  res[order(res$adj_IPSSM_p), ]
}

lr_shio <- eval_lr_subgroup(shio_no, "LFS_YEARS", "LFS_STATUS", shio_dom_vars, "Shiozawa_NonOv_LR_LFS")
cat("--- Shiozawa Lower-Risk IPSS-M (Non-overlap, LFS) ---\n")
print(head(lr_shio, 8))
write.csv(lr_shio, file.path(res_dir, "05a_lr_ipssm_subgroup_shiozawa.csv"), row.names = FALSE)

lr_gerst <- eval_lr_subgroup(gerst_no, "OS_YEARS", "OS_STATUS", gerst_sig_vars, "Gerstung_NonOv_LR_OS")
cat("\n--- Gerstung Lower-Risk IPSS-M (Non-overlap, OS) ---\n")
print(head(lr_gerst, 8))
write.csv(lr_gerst, file.path(res_dir, "05b_lr_ipssm_subgroup_gerstung.csv"), row.names = FALSE)

# ==============================================================================
# PART 4: SENSITIVITY CHECK — MISSING-GENE UNCERTAINTY (BEST / MEAN / WORST)
# ==============================================================================
cat("\n======================================================================\n")
cat("PART 4: MISSING-GENE SENSITIVITY (BEST / MEAN / WORST IPSS-M BASELINE)\n")
cat("======================================================================\n")
top_s <- res_shio_lfs_no$feature[1]
top_g <- res_gerst_os_no$feature[1]
sens_rows <- rbind(
  cbind(cohort = "Shiozawa_NonOv87_LFS", ipssm_scen = "mean", eval_single_addon(shio_no, "LFS_YEARS", "LFS_STATUS", "IPSSMscore_mean", top_s)),
  cbind(cohort = "Shiozawa_NonOv87_LFS", ipssm_scen = "best", eval_single_addon(shio_no, "LFS_YEARS", "LFS_STATUS", "IPSSMscore_best", top_s)),
  cbind(cohort = "Shiozawa_NonOv87_LFS", ipssm_scen = "worst", eval_single_addon(shio_no, "LFS_YEARS", "LFS_STATUS", "IPSSMscore_worst", top_s)),
  cbind(cohort = "Gerstung_NonOv87_OS", ipssm_scen = "mean", eval_single_addon(gerst_no, "OS_YEARS", "OS_STATUS", "IPSSMscore_mean", top_g)),
  cbind(cohort = "Gerstung_NonOv87_OS", ipssm_scen = "best", eval_single_addon(gerst_no, "OS_YEARS", "OS_STATUS", "IPSSMscore_best", top_g)),
  cbind(cohort = "Gerstung_NonOv87_OS", ipssm_scen = "worst", eval_single_addon(gerst_no, "OS_YEARS", "OS_STATUS", "IPSSMscore_worst", top_g))
)
print(sens_rows[, c("cohort", "ipssm_scen", "feature", "adj_HR", "LRT_p", "C_oof_base", "C_oof_new", "dC_oof", "cNRI_2y", "cNRI_3y")])
write.csv(sens_rows, file.path(res_dir, "06_missing_gene_sensitivity.csv"), row.names = FALSE)

cat("\nALL PROTOTYPE VALIDATION ANALYSES COMPLETED!\n")
