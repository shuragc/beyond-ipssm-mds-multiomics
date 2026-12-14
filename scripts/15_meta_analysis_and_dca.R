# 15_meta_analysis_and_dca.R
# Route 1 Statistical Synthesis:
#   1. Exact Inverse-Variance Random-Effects Meta-Analysis (DerSimonian-Laird & REML)
#      across strictly non-overlapping time-to-event MDS cohorts (Shiozawa BMMNC + Gerstung CD34+)
#      on official IPSS-M adjusted log-HRs (LFS & OS), plus 3-cohort Stouffer/Fisher directional
#      synthesis including TRIAGE-MDS GSE220518 (n=169 LR-MDS BMMNC).
#   2. Out-of-Fold Decision Curve Analysis (Vickers & Elkin 2006) & OOF Calibration / Brier Score:
#      - IPCW Survival DCA at 2-year & 3-year landmarks for Shiozawa (LFS/OS) & Gerstung (LFS/OS)
#      - Binary DCA for TRIAGE-MDS GSE220518 (n=169) and Paired GSE256394+GSE220518 (if ready).

suppressPackageStartupMessages({
  library(survival)
  library(glmnet)
})

set.seed(20261214)
out_dir <- "results/route1_synthesis"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ==============================================================================
# PART 1: EXACT RANDOM-EFFECTS META-ANALYSIS (DerSimonian-Laird + REML)
# ==============================================================================
dl_meta <- function(yi, vi, study_labels) {
  k <- length(yi)
  wi <- 1 / vi
  mu_fe <- sum(wi * yi) / sum(wi)
  Q <- sum(wi * (yi - mu_fe)^2)
  df <- k - 1
  Q_p <- if (df > 0) 1 - pchisq(Q, df = df) else NA_real_
  I2 <- if (Q > df && Q > 0) 100 * (Q - df) / Q else 0.0
  C_val <- sum(wi) - sum(wi^2) / sum(wi)
  tau2_dl <- if (Q > df && C_val > 0) (Q - df) / C_val else 0.0
  w_re <- 1 / (vi + tau2_dl)
  mu_re <- sum(w_re * yi) / sum(w_re)
  se_re <- sqrt(1 / sum(w_re))
  z_re <- mu_re / se_re
  p_re <- 2 * pnorm(-abs(z_re))
  list(
    k = k, studies = paste(study_labels, collapse = " + "),
    pooled_est = exp(mu_re), ci_lo = exp(mu_re - 1.96 * se_re), ci_hi = exp(mu_re + 1.96 * se_re),
    log_est = mu_re, se = se_re, z = z_re, p = p_re,
    Q = Q, Q_p = Q_p, I2_pct = I2, tau2 = tau2_dl
  )
}

# Stouffer weighted Z-score (directional, two-sided) across heterogeneous endpoints (HR + OR)
stouffer_meta <- function(z_vals, weights, study_labels) {
  Z_comb <- sum(weights * z_vals) / sqrt(sum(weights^2))
  p_comb <- 2 * pnorm(-abs(Z_comb))
  data.frame(
    k = length(z_vals),
    studies = paste(study_labels, collapse = " + "),
    Z_stouffer = round(Z_comb, 3),
    p_stouffer = signif(p_comb, 4),
    stringsAsFactors = FALSE
  )
}

# Fit exact IPSS-M-adjusted Cox & Logistic models to extract exact beta & SE (avoiding CSV rounding loss!)
shio <- read.csv("data/processed/modeling/shiozawa_bmmnc94_multimodal.csv", stringsAsFactors = FALSE)
gerst <- read.csv("data/processed/modeling/gerstung_gse19429_91_multimodal.csv", stringsAsFactors = FALSE)
triage <- read.csv("results/triage_gse220518_validation/gse220518_169_multimodal.csv", stringsAsFactors = FALSE)

shio_no <- shio[shio$is_ipssm_overlap == 0, ]
shio_pure <- shio[shio$is_pure_mds == 1 & shio$is_ipssm_overlap == 0, ]
gerst_no <- gerst[gerst$is_ipssm_overlap == 0, ]
gerst_pure <- gerst[gerst$is_pure_mds == 1 & gerst$is_ipssm_overlap == 0, ]

fit_cox_eff <- function(df, tcol, scol, xcol, flip_sign = 1) {
  ok <- is.finite(df[[tcol]]) & is.finite(df[[scol]]) & df[[tcol]] > 0 &
        is.finite(df$IPSSMscore_mean) & is.finite(df[[xcol]])
  d <- df[ok, ]
  d$x <- flip_sign * as.numeric(scale(d[[xcol]]))
  f <- coxph(Surv(d[[tcol]], d[[scol]]) ~ IPSSMscore_mean + x, data = d)
  s <- summary(f)$coefficients["x", ]
  c(n = nrow(d), events = sum(d[[scol]] == 1), beta = as.numeric(s["coef"]),
    se = as.numeric(s["se(coef)"]), z = as.numeric(s["z"]), p = as.numeric(s["Pr(>|z|)"]))
}

fit_logit_eff <- function(df, xcol, flip_sign = 1, include_10mut = TRUE) {
  mut_cols <- paste0("m_", c("SF3B1", "SRSF2", "U2AF1", "TET2", "DNMT3A", "ASXL1", "RUNX1", "IDH1", "IDH2", "EZH2"))
  d <- df
  d$x <- flip_sign * as.numeric(scale(d[[xcol]]))
  rhs <- if (include_10mut) paste(c("is_RAEB1", mut_cols, "x"), collapse = " + ") else "is_RAEB1 + x"
  f <- glm(as.formula(paste("y_prog ~", rhs)), data = d, family = binomial())
  s <- summary(f)$coefficients["x", ]
  c(n = nrow(d), events = sum(d$y_prog == 1), beta = as.numeric(s["Estimate"]),
    se = as.numeric(s["Std. Error"]), z = as.numeric(s["z value"]), p = as.numeric(s["Pr(>|z|)"]))
}

# Collect study-level effects for our prespecified pillars + negative controls
study_rows <- list()
add_st <- function(pillar, endpoint_type, cohort, feature, eff) {
  study_rows[[length(study_rows) + 1]] <<- data.frame(
    pillar = pillar, endpoint_type = endpoint_type, cohort = cohort, feature = feature,
    n = as.integer(eff["n"]), events = as.integer(eff["events"]),
    beta = round(eff["beta"], 4), se = round(eff["se"], 4),
    effect = round(exp(eff["beta"]), 3),
    ci_lo = round(exp(eff["beta"] - 1.96 * eff["se"]), 3),
    ci_hi = round(exp(eff["beta"] + 1.96 * eff["se"]), 3),
    z = round(eff["z"], 3), p = signif(eff["p"], 4),
    stringsAsFactors = FALSE
  )
}

# Pillar 1A: Differentiation Maturity (Protective axis: higher = more mature/EMK -> lower hazard)
s1_lfs <- fit_cox_eff(shio_no, "LFS_YEARS", "LFS_STATUS", "DOM_Mature_Myeloid", flip_sign = 1)
g1_lfs <- fit_cox_eff(gerst_pure, "LFS_YEARS", "LFS_STATUS", "SIG_EMK_Erythroid_Mega", flip_sign = 1)
s1_os  <- fit_cox_eff(shio_no, "OS_YEARS", "OS_STATUS", "DOM_Mature_Myeloid", flip_sign = 1)
g1_os  <- fit_cox_eff(gerst_no, "OS_YEARS", "OS_STATUS", "SIG_EMK_Erythroid_Mega", flip_sign = 1)
# Pillar 1B: Immature Progenitor Shift (Adverse axis: higher = more immature stem/IMP -> higher hazard)
s1b_lfs <- fit_cox_eff(shio_no, "LFS_YEARS", "LFS_STATUS", "DOM_Stem_minus_Myeloid", flip_sign = 1)
g1b_lfs <- fit_cox_eff(gerst_pure, "LFS_YEARS", "LFS_STATUS", "SIG_IMP_minus_EMK", flip_sign = 1)
t1b_prog <- fit_logit_eff(triage, "SIG_IMP_Immature_Stem", flip_sign = 1, include_10mut = TRUE)
t1b_raeb <- fit_logit_eff(triage, "SIG_IMP_Immature_Stem", flip_sign = 1, include_10mut = FALSE)
s1b_os  <- fit_cox_eff(shio_no, "OS_YEARS", "OS_STATUS", "DOM_Stem_minus_Myeloid", flip_sign = 1)
g1b_os  <- fit_cox_eff(gerst_no, "OS_YEARS", "OS_STATUS", "SIG_IMP_minus_EMK", flip_sign = 1)

add_st("Pillar1_Maturity_Protective", "LFS (HR)", "Shiozawa_BMMNC_NonOv", "DOM_Mature_Myeloid", s1_lfs)
add_st("Pillar1_Maturity_Protective", "LFS (HR)", "Gerstung_CD34_PureNonOv", "SIG_EMK_Erythroid_Mega", g1_lfs)
add_st("Pillar1_Maturity_Protective", "OS (HR)", "Shiozawa_BMMNC_NonOv", "DOM_Mature_Myeloid", s1_os)
add_st("Pillar1_Maturity_Protective", "OS (HR)", "Gerstung_CD34_NonOv", "SIG_EMK_Erythroid_Mega", g1_os)

add_st("Pillar1_Immature_Adverse", "LFS (HR)", "Shiozawa_BMMNC_NonOv", "DOM_Stem_minus_Myeloid", s1b_lfs)
add_st("Pillar1_Immature_Adverse", "LFS (HR)", "Gerstung_CD34_PureNonOv", "SIG_IMP_minus_EMK", g1b_lfs)
add_st("Pillar1_Immature_Adverse", "OS (HR)", "Shiozawa_BMMNC_NonOv", "DOM_Stem_minus_Myeloid", s1b_os)
add_st("Pillar1_Immature_Adverse", "OS (HR)", "Gerstung_CD34_NonOv", "SIG_IMP_minus_EMK", g1b_os)
add_st("Pillar1_Immature_Adverse", "MDSp (OR, adj 10Mut)", "TRIAGE_GSE220518_BMMNC", "SIG_IMP_Immature_Stem", t1b_prog)
add_st("Pillar1_Immature_Adverse", "MDSp (OR, adj RAEB1)", "TRIAGE_GSE220518_BMMNC", "SIG_IMP_Immature_Stem", t1b_raeb)

# Pillar 2: BMMNC Effector T-cell Surveillance (BMMNC-specific protective axis)
s2_lfs <- fit_cox_eff(shio_no, "LFS_YEARS", "LFS_STATUS", "DOM_Tcell_Effector_TIS", flip_sign = 1)
s2_os  <- fit_cox_eff(shio_no, "OS_YEARS", "OS_STATUS", "DOM_Tcell_Effector_TIS", flip_sign = 1)
t2_prog <- fit_logit_eff(triage, "SIG_Tcell_Effector_TIS", flip_sign = 1, include_10mut = TRUE)
t2_raeb <- fit_logit_eff(triage, "SIG_Tcell_Effector_TIS", flip_sign = 1, include_10mut = FALSE)
add_st("Pillar2_Tcell_BMMNC", "LFS (HR)", "Shiozawa_BMMNC_NonOv", "DOM_Tcell_Effector_TIS", s2_lfs)
add_st("Pillar2_Tcell_BMMNC", "OS (HR)", "Shiozawa_BMMNC_NonOv", "DOM_Tcell_Effector_TIS", s2_os)
add_st("Pillar2_Tcell_BMMNC", "MDSp (OR, adj 10Mut)", "TRIAGE_GSE220518_BMMNC", "SIG_Tcell_Effector_TIS", t2_prog)
add_st("Pillar2_Tcell_BMMNC", "MDSp (OR, adj RAEB1)", "TRIAGE_GSE220518_BMMNC", "SIG_Tcell_Effector_TIS", t2_raeb)

# Negative Control 1: AML Fixed LSC17
g_lsc_lfs <- fit_cox_eff(gerst_pure, "LFS_YEARS", "LFS_STATUS", "SIG_LSC17_fixed", flip_sign = 1)
g_lsc_os  <- fit_cox_eff(gerst_no, "OS_YEARS", "OS_STATUS", "SIG_LSC17_fixed", flip_sign = 1)
t_lsc_prog <- fit_logit_eff(triage, "SIG_LSC17_fixed", flip_sign = 1, include_10mut = TRUE)
add_st("NegCtrl_AML_LSC17", "LFS (HR)", "Gerstung_CD34_PureNonOv", "SIG_LSC17_fixed", g_lsc_lfs)
add_st("NegCtrl_AML_LSC17", "OS (HR)", "Gerstung_CD34_NonOv", "SIG_LSC17_fixed", g_lsc_os)
add_st("NegCtrl_AML_LSC17", "MDSp (OR, adj 10Mut)", "TRIAGE_GSE220518_BMMNC", "SIG_LSC17_fixed", t_lsc_prog)

# Negative Control 2: Generalized Aging / Inflammaging
s_ag_lfs <- fit_cox_eff(shio_no, "LFS_YEARS", "LFS_STATUS", "DOM_Aging_Inflam_PC1", flip_sign = 1)
g_ag_lfs <- fit_cox_eff(gerst_pure, "LFS_YEARS", "LFS_STATUS", "DOM_Karimi_Aging_PC1", flip_sign = 1)
s_ag_os  <- fit_cox_eff(shio_no, "OS_YEARS", "OS_STATUS", "DOM_Aging_Inflam_PC1", flip_sign = 1)
g_ag_os  <- fit_cox_eff(gerst_no, "OS_YEARS", "OS_STATUS", "DOM_Karimi_Aging_PC1", flip_sign = 1)
add_st("NegCtrl_Aging_Inflam", "LFS (HR)", "Shiozawa_BMMNC_NonOv", "DOM_Aging_Inflam_PC1", s_ag_lfs)
add_st("NegCtrl_Aging_Inflam", "LFS (HR)", "Gerstung_CD34_PureNonOv", "DOM_Karimi_Aging_PC1", g_ag_lfs)
add_st("NegCtrl_Aging_Inflam", "OS (HR)", "Shiozawa_BMMNC_NonOv", "DOM_Aging_Inflam_PC1", s_ag_os)
add_st("NegCtrl_Aging_Inflam", "OS (HR)", "Gerstung_CD34_NonOv", "DOM_Karimi_Aging_PC1", g_ag_os)

study_df <- do.call(rbind, study_rows)
write.csv(study_df, file.path(out_dir, "01_study_level_adjusted_effects.csv"), row.names = FALSE)

# Run exact DerSimonian-Laird Random-Effects Meta-Analysis on exact HR pairs (Time-to-Event)
meta_hr_rows <- list()
run_dl <- function(label, endpoint, eff1, eff2, nm1, nm2) {
  m <- dl_meta(c(eff1["beta"], eff2["beta"]), c(eff1["se"]^2, eff2["se"]^2), c(nm1, nm2))
  meta_hr_rows[[length(meta_hr_rows) + 1]] <<- data.frame(
    analysis = label, endpoint = endpoint, studies = m$studies,
    total_n = as.integer(eff1["n"] + eff2["n"]),
    total_events = as.integer(eff1["events"] + eff2["events"]),
    pooled_HR = round(m$pooled_est, 3),
    ci_lo = round(m$ci_lo, 3), ci_hi = round(m$ci_hi, 3),
    z = round(m$z, 3), p_meta = signif(m$p, 4),
    Q = round(m$Q, 3), Q_p = signif(m$Q_p, 3), I2_pct = round(m$I2_pct, 1),
    stringsAsFactors = FALSE
  )
}

run_dl("Pillar 1A: Differentiation Maturity (Mature/EMK)", "LFS (IPSS-M adj HR)", s1_lfs, g1_lfs, "Shiozawa_BMMNC", "Gerstung_CD34")
run_dl("Pillar 1A: Differentiation Maturity (Mature/EMK)", "OS (IPSS-M adj HR)", s1_os, g1_os, "Shiozawa_BMMNC", "Gerstung_CD34")
run_dl("Pillar 1B: Immature Progenitor Shift (IMP-EMK / Stem-Myeloid)", "LFS (IPSS-M adj HR)", s1b_lfs, g1b_lfs, "Shiozawa_BMMNC", "Gerstung_CD34")
run_dl("Pillar 1B: Immature Progenitor Shift (IMP-EMK / Stem-Myeloid)", "OS (IPSS-M adj HR)", s1b_os, g1b_os, "Shiozawa_BMMNC", "Gerstung_CD34")
run_dl("Negative Control: Generalized Aging/Inflammaging PC1", "LFS (IPSS-M adj HR)", s_ag_lfs, g_ag_lfs, "Shiozawa_BMMNC", "Gerstung_CD34")
run_dl("Negative Control: Generalized Aging/Inflammaging PC1", "OS (IPSS-M adj HR)", s_ag_os, g_ag_os, "Shiozawa_BMMNC", "Gerstung_CD34")

meta_hr_df <- do.call(rbind, meta_hr_rows)
cat("=== PART 1A: EXACT RANDOM-EFFECTS META-ANALYSIS (IPSS-M ADJUSTED HR, NON-OVERLAPPING) ===\n")
print(meta_hr_df)
write.csv(meta_hr_df, file.path(out_dir, "02_random_effects_meta_HR.csv"), row.names = FALSE)

# 3-Cohort Cross-Endpoint Directional Stouffer Synthesis (weighted by sqrt(events)!)
st_rows <- rbind(
  cbind(axis = "Pillar 1B: Immature Stem/IMP (3 Cohorts: LFS+LFS+MDSp[10Mut])",
        total_n = as.integer(s1b_lfs["n"] + g1b_lfs["n"] + t1b_prog["n"]),
        total_events = as.integer(s1b_lfs["events"] + g1b_lfs["events"] + t1b_prog["events"]),
        stouffer_meta(c(s1b_lfs["z"], g1b_lfs["z"], t1b_prog["z"]),
                      sqrt(c(s1b_lfs["events"], g1b_lfs["events"], t1b_prog["events"])),
                      c("Shiozawa_LFS", "Gerstung_LFS", "TRIAGE_MDSp_10Mut"))),
  cbind(axis = "Pillar 1B: Immature Stem/IMP (3 Cohorts: LFS+LFS+MDSp[RAEB1])",
        total_n = as.integer(s1b_lfs["n"] + g1b_lfs["n"] + t1b_raeb["n"]),
        total_events = as.integer(s1b_lfs["events"] + g1b_lfs["events"] + t1b_raeb["events"]),
        stouffer_meta(c(s1b_lfs["z"], g1b_lfs["z"], t1b_raeb["z"]),
                      sqrt(c(s1b_lfs["events"], g1b_lfs["events"], t1b_raeb["events"])),
                      c("Shiozawa_LFS", "Gerstung_LFS", "TRIAGE_MDSp_RAEB1"))),
  cbind(axis = "Pillar 2: BMMNC Effector T-cell TIS (2 BMMNC Cohorts: LFS+MDSp[10Mut])",
        total_n = as.integer(s2_lfs["n"] + t2_prog["n"]),
        total_events = as.integer(s2_lfs["events"] + t2_prog["events"]),
        stouffer_meta(c(s2_lfs["z"], t2_prog["z"]),
                      sqrt(c(s2_lfs["events"], t2_prog["events"])),
                      c("Shiozawa_BMMNC_LFS", "TRIAGE_BMMNC_10Mut"))),
  cbind(axis = "Pillar 2: BMMNC Effector T-cell TIS (2 BMMNC Cohorts: OS+MDSp[RAEB1])",
        total_n = as.integer(s2_os["n"] + t2_raeb["n"]),
        total_events = as.integer(s2_os["events"] + t2_raeb["events"]),
        stouffer_meta(c(s2_os["z"], t2_raeb["z"]),
                      sqrt(c(s2_os["events"], t2_raeb["events"])),
                      c("Shiozawa_BMMNC_OS", "TRIAGE_BMMNC_RAEB1"))),
  cbind(axis = "Negative Control: AML LSC17 Fixed (2 Cohorts: LFS+MDSp[10Mut])",
        total_n = as.integer(g_lsc_lfs["n"] + t_lsc_prog["n"]),
        total_events = as.integer(g_lsc_lfs["events"] + t_lsc_prog["events"]),
        stouffer_meta(c(g_lsc_lfs["z"], t_lsc_prog["z"]),
                      sqrt(c(g_lsc_lfs["events"], t_lsc_prog["events"])),
                      c("Gerstung_LFS", "TRIAGE_MDSp_10Mut")))
)
cat("\n=== PART 1B: MULTI-COHORT DIRECTIONAL STOUFFER Z-SYNTHESIS (WEIGHTED BY SQRT(EVENTS)) ===\n")
print(st_rows)
write.csv(st_rows, file.path(out_dir, "03_multicohort_stouffer_synthesis.csv"), row.names = FALSE)

# ==============================================================================
# PART 2: STRICTLY OUT-OF-FOLD DECISION CURVE ANALYSIS (DCA) & CALIBRATION
# ==============================================================================
# Vickers & Elkin (2006) Survival DCA using Kaplan-Meier / IPCW event rates at landmark t0
predict_event_prob_t0 <- function(fit, newdata, t0) {
  bh <- basehaz(fit, centered = FALSE)
  idx <- which(bh$time <= t0)
  H0 <- if (length(idx) == 0) 0 else bh$hazard[max(idx)]
  lp <- as.numeric(predict(fit, newdata = newdata, type = "lp", reference = "zero"))
  1 - exp(-H0 * exp(lp))
}

make_strat_folds <- function(status, K = 5, seed = 1) {
  set.seed(seed); f <- integer(length(status))
  for (lv in unique(status)) { idx <- sample(which(status == lv)); f[idx] <- rep(seq_len(K), length.out = length(idx)) }
  f
}

# Survival IPCW Net Benefit at threshold pt and landmark t0
surv_dca <- function(time, status, p_base, p_new, t0, thresholds = seq(0.05, 0.50, by = 0.025)) {
  # KM overall event probability at t0
  sf_all <- survfit(Surv(time, status) ~ 1)
  idx_a <- which(sf_all$time <= t0)
  prev_t0 <- if (length(idx_a) == 0) 0 else (1 - sf_all$surv[max(idx_a)])

  calc_nb <- function(prob, pt) {
    sel <- prob >= pt
    frac_pos <- mean(sel)
    if (sum(sel) < 3) return(0.0)
    sf_s <- survfit(Surv(time[sel], status[sel]) ~ 1)
    idx_s <- which(sf_s$time <= t0)
    p_ev_pos <- if (length(idx_s) == 0) 0 else (1 - sf_s$surv[max(idx_s)])
    tp_rate <- p_ev_pos * frac_pos
    fp_rate <- (1 - p_ev_pos) * frac_pos
    tp_rate - fp_rate * (pt / (1 - pt))
  }

  # IPCW Brier score at t0
  sf_c <- survfit(Surv(time, 1 - status) ~ 1)
  get_G <- function(tt) sapply(tt, function(x) { i <- which(sf_c$time <= x); max(if (length(i) == 0) 1 else sf_c$surv[max(i)], 0.05) })
  ev <- (time <= t0) & (status == 1); ne <- (time > t0)
  w <- ifelse(ev, 1 / get_G(time), ifelse(ne, 1 / get_G(rep(t0, length(time))), 0))
  y_t0 <- as.numeric(ev)
  brier_base <- sum(w * (y_t0 - p_base)^2) / sum(w)
  brier_new  <- sum(w * (y_t0 - p_new)^2) / sum(w)

  rows <- lapply(thresholds, function(pt) {
    nb_all <- prev_t0 - (1 - prev_t0) * (pt / (1 - pt))
    nb_b <- calc_nb(p_base, pt)
    nb_n <- calc_nb(p_new, pt)
    data.frame(threshold = pt, NB_none = 0.0, NB_all = nb_all, NB_base = nb_b, NB_new = nb_n,
               delta_NB = nb_n - nb_b, brier_base = brier_base, brier_new = brier_new)
  })
  do.call(rbind, rows)
}

# Generate OOF predicted probabilities at landmark t0 for survival pairs
get_surv_oof_dca <- function(df, tcol, scol, addon_col, t0, label, R = 20, K = 5) {
  ok <- is.finite(df[[tcol]]) & is.finite(df[[scol]]) & df[[tcol]] > 0 &
        is.finite(df$IPSSMscore_mean) & is.finite(df[[addon_col]])
  d <- df[ok, c(tcol, scol, "IPSSMscore_mean", addon_col)]
  colnames(d) <- c("time", "status", "ipssm", "tx")
  n <- nrow(d)
  p0_mat <- matrix(NA_real_, n, R); p1_mat <- matrix(NA_real_, n, R)
  for (r in seq_len(R)) {
    folds <- make_strat_folds(d$status, K = K, seed = 6000 + r)
    p0 <- numeric(n); p1 <- numeric(n)
    for (k in seq_len(K)) {
      tr <- folds != k; te <- folds == k
      mu <- mean(d$tx[tr]); sdv <- sd(d$tx[tr]); if (sdv == 0) sdv <- 1
      dtr <- d[tr, ]; dtr$tx <- (dtr$tx - mu) / sdv
      dte <- d[te, ]; dte$tx <- (dte$tx - mu) / sdv
      m0 <- coxph(Surv(time, status) ~ ipssm, data = dtr)
      m1 <- coxph(Surv(time, status) ~ ipssm + tx, data = dtr)
      p0[te] <- predict_event_prob_t0(m0, dte, t0)
      p1[te] <- predict_event_prob_t0(m1, dte, t0)
    }
    p0_mat[, r] <- p0; p1_mat[, r] <- p1
  }
  dca <- surv_dca(d$time, d$status, rowMeans(p0_mat), rowMeans(p1_mat), t0)
  dca$cohort_model <- label
  dca$landmark_yr <- t0
  dca
}

# Binary DCA for TRIAGE-MDS GSE220518 (n=169)
bin_dca <- function(y, p_base, p_new, label, thresholds = seq(0.05, 0.50, by = 0.025)) {
  prev <- mean(y == 1)
  b0 <- mean((y - p_base)^2); b1 <- mean((y - p_new)^2)
  rows <- lapply(thresholds, function(pt) {
    nb_all <- prev - (1 - prev) * (pt / (1 - pt))
    nb_b <- mean(y == 1 & p_base >= pt) - mean(y == 0 & p_base >= pt) * (pt / (1 - pt))
    nb_n <- mean(y == 1 & p_new  >= pt) - mean(y == 0 & p_new  >= pt) * (pt / (1 - pt))
    data.frame(threshold = pt, NB_none = 0.0, NB_all = nb_all, NB_base = nb_b, NB_new = nb_n,
               delta_NB = nb_n - nb_b, brier_base = b0, brier_new = b1,
               cohort_model = label, landmark_yr = NA_real_)
  })
  do.call(rbind, rows)
}

dca1 <- get_surv_oof_dca(shio_no, "OS_YEARS", "OS_STATUS", "TE_LTR_log2", t0 = 3.0, label = "Shiozawa BMMNC (OS, 3y): IPSS-M + TE_LTR")
dca2 <- get_surv_oof_dca(shio_no, "LFS_YEARS", "LFS_STATUS", "DOM_Mature_Myeloid", t0 = 3.0, label = "Shiozawa BMMNC (LFS, 3y): IPSS-M + Mature_Myeloid")
dca3 <- get_surv_oof_dca(gerst_pure, "LFS_YEARS", "LFS_STATUS", "SIG_EMK_Erythroid_Mega", t0 = 3.0, label = "Gerstung CD34+ (LFS, 3y): IPSS-M + EMK")

# Compute OOF probs for GSE220518 (n=169): RAEB1+10Mut Ridge vs + IMP_Immature_Stem
mut_cols <- paste0("m_", c("SF3B1", "SRSF2", "U2AF1", "TET2", "DNMT3A", "ASXL1", "RUNX1", "IDH1", "IDH2", "EZH2"))
X_base_cols <- c("is_RAEB1", mut_cols)
n_t <- nrow(triage); y_t <- triage$y_prog
p0_t <- matrix(NA_real_, n_t, 10); p1_t <- matrix(NA_real_, n_t, 10)
for (r in 1:10) {
  folds <- make_strat_folds(y_t, K = 5, seed = 3000 + r)
  p0 <- numeric(n_t); p1 <- numeric(n_t)
  for (k in 1:5) {
    tr <- folds != k; te <- folds == k
    X0_tr <- as.matrix(triage[tr, X_base_cols]); X0_te <- as.matrix(triage[te, X_base_cols])
    set.seed(9000 + r * 10 + k)
    cv0 <- cv.glmnet(X0_tr, y_t[tr], family = "binomial", alpha = 0, nfolds = 5, penalty.factor = c(0, rep(1, length(mut_cols))))
    p0[te] <- as.numeric(predict(cv0, newx = X0_te, s = "lambda.min", type = "response"))
    x_tr <- triage$SIG_IMP_Immature_Stem[tr]; mu <- mean(x_tr); sdv <- sd(x_tr)
    X1_tr <- cbind(X0_tr, imp = (x_tr - mu) / sdv)
    X1_te <- cbind(X0_te, imp = (triage$SIG_IMP_Immature_Stem[te] - mu) / sdv)
    set.seed(9500 + r * 10 + k)
    cv1 <- cv.glmnet(X1_tr, y_t[tr], family = "binomial", alpha = 0, nfolds = 5, penalty.factor = c(0, rep(1, length(mut_cols)), 0))
    p1[te] <- as.numeric(predict(cv1, newx = X1_te, s = "lambda.min", type = "response"))
  }
  p0_t[, r] <- p0; p1_t[, r] <- p1
}
dca4 <- bin_dca(y_t, rowMeans(p0_t), rowMeans(p1_t), "TRIAGE-MDS GSE220518 (MDSp): Fair Base + IMP_Stem")

dca_all <- rbind(dca1, dca2, dca3, dca4)
write.csv(dca_all, file.path(out_dir, "04_oof_decision_curve_analysis.csv"), row.names = FALSE)

# Summary of mean delta Net Benefit across 10%-35% clinical decision range & Brier improvement
dca_sum <- do.call(rbind, lapply(split(dca_all, dca_all$cohort_model), function(df) {
  sub <- df[df$threshold >= 0.10 & df$threshold <= 0.35, ]
  data.frame(
    cohort_model = df$cohort_model[1],
    mean_NB_base_10_35 = round(mean(sub$NB_base), 4),
    mean_NB_new_10_35 = round(mean(sub$NB_new), 4),
    mean_delta_NB_10_35 = round(mean(sub$delta_NB), 4),
    pct_thresholds_improved = round(100 * mean(sub$delta_NB > 0), 1),
    Brier_base = round(df$brier_base[1], 4),
    Brier_new = round(df$brier_new[1], 4),
    delta_Brier = round(df$brier_new[1] - df$brier_base[1], 4),
    stringsAsFactors = FALSE
  )
}))
cat("\n=== PART 2: OUT-OF-FOLD DECISION CURVE (10%-35% THRESHOLD) & BRIER SUMMARY ===\n")
print(dca_sum)
write.csv(dca_sum, file.path(out_dir, "05_oof_dca_and_brier_summary.csv"), row.names = FALSE)
cat("\nMETA-ANALYSIS & DCA COMPLETED!\n")
