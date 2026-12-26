#!/usr/bin/env Rscript
# ==============================================================================
# 27e_v2_r4_unified_oof_and_fg.R
# Single-source unified R4A statistical recalculation resolving M_new17, M_new18,
# and M_new12 (unrounded Fine-Gray Wald BH-FDR) with ZERO partial column splicing:
#
#   1. Reuses EXACT in-fold composite/PCA builders from 27_v2_unified_pure_mds_benchmark.R
#      across ALL single-axis Cox models, 20-repeat Q1/Med/Q3, ID-grouped bootstrap
#      (saving TRUE n_boot_valid), AND strict in-fold H0_train(t) 2y/3y calibration & DCA.
#   2. Runs ALL 4 Cox Nested Ridge models ONCE with the EXACT locked 27.R feature sets
#      (65Tx in Shiozawa; 11Sig including SIG_Myeloid_GMP in Gerstung) and seeds, generating
#      base/new/delta/Q1/Med/Q3/pooled/paired-diffs/lambda/fail-logs from ONE coherent run.
#   3. Runs TRIAGE Pure MDS (n=166) ONCE on saved 20x5 folds with locked penalty.factor,
#      logging 0/100 solver failures, aligned ID-grouped inner-CV bootstrap (TRUE n_boot_valid),
#      and Binary_MDSp calibration & 11-threshold DCA.
#   4. Enforces HARD unrounded mathematical assertions before writing:
#        - wf_delta == wf_new - wf_base  (tol < 1e-12 across all 35 rows)
#        - pool_delta == pool_new - pool_base (tol < 1e-12 across all 35 rows)
#        - paired_vs_ridge_wf_delta == wf_delta_single - wf_delta_ridge (tol < 1e-12 across all 25 Cox models)
#   5. Recomputes Shiozawa Fine-Gray competing risks with UNROUNDED Wald p-values from
#      crr$coef / sqrt(diag(crr$var)) prior to 12-test BH-FDR (M_new12).
# ==============================================================================

suppressPackageStartupMessages({
  library(survival)
  library(glmnet)
  library(cmprsk)
})

args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
script_dir <- if (length(file_arg) > 0) dirname(normalizePath(sub("^--file=", "", file_arg[1]))) else getwd()
root_dir <- normalizePath(file.path(script_dir, ".."))
setwd(root_dir)

out_dir <- file.path("results", "v2_reanalysis")
clean_dir <- file.path(out_dir, "clean_inputs")

CAL_ONLY <- "--cal-only" %in% commandArgs(trailingOnly = TRUE)
cat(sprintf("=== 27e: R4A Unified Single-Source OOF/Ridge/Calibration/DCA & Unrounded Fine-Gray (CAL_ONLY=%s) ===\n", CAL_ONLY))

# ==============================================================================
# 0. Load Clean Pure-MDS Inputs, Shiozawa Raw 65-Tx Features & Saved Outer Folds
# ==============================================================================
sh_mm <- read.csv(file.path(clean_dir, "shiozawa_bmmnc94_multimodal_v2.csv"), stringsAsFactors = FALSE)
ge_mm <- read.csv(file.path(clean_dir, "gerstung_gse19429_91_multimodal_v2.csv"), stringsAsFactors = FALSE)
tr_mm <- read.csv(file.path(clean_dir, "triage_gse220518_169_multimodal_v2.csv"), stringsAsFactors = FALSE)
sh_tx_raw <- read.csv("data/processed/audit_tables/shiozawa_bmmnc94_transcriptome_scores.csv", stringsAsFactors = FALSE, check.names = FALSE)
folds_all <- read.csv(file.path(out_dir, "15_shared_outer_folds.csv"), stringsAsFactors = FALSE)

# Exact pure-MDS non-overlapping analytic subsets (identical to 27.R)
sh_p <- sh_mm[sh_mm$is_pure_mds_v2 == 1 & sh_mm$is_ipssm_overlap == 0, , drop = FALSE]
sh_lfs <- sh_p[is.finite(sh_p$LFS_YEARS) & sh_p$LFS_YEARS > 0 & is.finite(sh_p$LFS_STATUS) & is.finite(sh_p$IPSSMscore_mean), , drop = FALSE]
sh_os  <- sh_p[is.finite(sh_p$OS_YEARS)  & sh_p$OS_YEARS  > 0 & is.finite(sh_p$OS_STATUS)  & is.finite(sh_p$IPSSMscore_mean), , drop = FALSE]

ge_p <- ge_mm[ge_mm$is_pure_mds_v2 == 1 & ge_mm$is_ipssm_overlap == 0, , drop = FALSE]
ge_lfs <- ge_p[is.finite(ge_p$LFS_YEARS) & ge_p$LFS_YEARS > 0 & is.finite(ge_p$LFS_STATUS) & is.finite(ge_p$IPSSMscore_mean), , drop = FALSE]
ge_os  <- ge_p[is.finite(ge_p$OS_YEARS)  & ge_p$OS_YEARS  > 0 & is.finite(ge_p$OS_STATUS)  & is.finite(ge_p$IPSSMscore_mean), , drop = FALSE]

tr_p <- tr_mm[tr_mm$is_pure_mds_v2 == 1, , drop = FALSE]
stopifnot(nrow(sh_lfs) == 64, sum(sh_lfs$LFS_STATUS == 1) == 13,
          nrow(sh_os) == 65,  sum(sh_os$OS_STATUS == 1) == 13,
          nrow(ge_lfs) == 74, sum(ge_lfs$LFS_STATUS == 1) == 29,
          nrow(ge_os) == 75,  sum(ge_os$OS_STATUS == 1) == 25,
          nrow(tr_p) == 166,  sum(tr_p$y_prog == 1) == 30)

# Align Shiozawa raw 65-Tx table cleanly to sh_lfs and sh_os by ID
sh_tx_cols <- setdiff(colnames(sh_tx_raw), "ID")
stopifnot(length(sh_tx_cols) == 65)
sh_lfs_raw <- sh_tx_raw[match(sh_lfs$ID, sh_tx_raw$ID), , drop = FALSE]
sh_os_raw  <- sh_tx_raw[match(sh_os$ID,  sh_tx_raw$ID), , drop = FALSE]
stopifnot(all(sh_lfs_raw$ID == sh_lfs$ID), all(sh_os_raw$ID == sh_os$ID))

# Exact component column definitions from 27.R
sh_aging_cols <- grep("^Aging_", sh_tx_cols, value = TRUE)
sh_myeloid_cols <- intersect(c("Cellular_Decomposition_GMP-like", "Cellular_Decomposition_Promono-like",
                               "Cellular_Decomposition_Monocyte-like", "Cellular_Decomposition_Myeloid",
                               "Cellular_Decomposition_Myeloid-like"), sh_tx_cols)
sh_immature_cols <- intersect(c("Cellular_Decomposition_HSC-like", "Cellular_Decomposition_Progenitor-like",
                                "Cellular_Decomposition_HSC/Prog", "Immunology_Stemness"), sh_tx_cols)
sh_tcell_cols <- intersect(c("Immunology_CD8+ T cells", "Immunology_Cytotoxic cells", "Immunology_T cells",
                             "Immunology_Effectors", "Immunology_Central memory", "Immunology_Cytotolytic score",
                             "Immunology_TIS"), sh_tx_cols)
sh_exhaust_cols <- intersect(c("Immunology_Exhausted CD8+ T cells", "Immunology_Exhausted progenitors",
                               "Immunology_Terminal exhausted", "Immunology_Negative ICP (manually curated)",
                               "Immunology_CART dysfunction"), sh_tx_cols)
ge_kss_cols <- grep("^KARIMI_SS_", colnames(ge_mm), value = TRUE)

# Reconstruct exact 20x5 fold matrices from 15_shared_outer_folds.csv
get_fold_mat <- function(coh_name, ids) {
  sub <- folds_all[folds_all$cohort == coh_name, , drop = FALSE]
  idx <- match(ids, sub$ID)
  stopifnot(!any(is.na(idx)), nrow(sub) == length(ids))
  rep_cols <- paste0("Rep", 1:20)
  as.matrix(sub[idx, rep_cols, drop = FALSE])
}

folds_list <- list(
  Shiozawa_PureNonOv_LFS = get_fold_mat("Shiozawa_PureNonOv_LFS", sh_lfs$ID),
  Shiozawa_PureNonOv_OS  = get_fold_mat("Shiozawa_PureNonOv_OS",  sh_os$ID),
  Gerstung_PureNonOv_LFS = get_fold_mat("Gerstung_PureNonOv_LFS", ge_lfs$ID),
  Gerstung_PureNonOv_OS  = get_fold_mat("Gerstung_PureNonOv_OS",  ge_os$ID),
  TRIAGE_PureMDS_166     = get_fold_mat("TRIAGE_PureMDS_166",     tr_p$UPN)
)
R_REP <- 20L; K_FOLD <- 5L

# ==============================================================================
# 1. Exact Native In-Fold Preprocessing & Metric Helpers (Identical to 27.R)
# ==============================================================================
transform_shio_axis_infold <- function(axis_name, raw_df, te_df, tr_idx, te_idx) {
  fit_mean_z <- function(cols) {
    M_tr <- as.matrix(raw_df[tr_idx, cols, drop = FALSE])
    M_te <- as.matrix(raw_df[te_idx, cols, drop = FALSE])
    mu <- colMeans(M_tr, na.rm = TRUE); sdv <- apply(M_tr, 2, sd, na.rm = TRUE)
    sdv[!is.finite(sdv) | sdv == 0] <- 1
    z_tr <- rowMeans(scale(M_tr, center = mu, scale = sdv), na.rm = TRUE)
    z_te <- rowMeans(scale(M_te, center = mu, scale = sdv), na.rm = TRUE)
    m2 <- mean(z_tr, na.rm = TRUE); s2 <- sd(z_tr, na.rm = TRUE)
    if (!is.finite(s2) || s2 == 0) s2 <- 1
    list(tr = (z_tr - m2) / s2, te = (z_te - m2) / s2)
  }
  if (axis_name == "DOM_Mature_Myeloid") return(fit_mean_z(sh_myeloid_cols))
  if (axis_name == "DOM_Stem_Progenitor") return(fit_mean_z(sh_immature_cols))
  if (axis_name == "DOM_Tcell_Effector_TIS") return(fit_mean_z(sh_tcell_cols))
  if (axis_name == "DOM_Tcell_Exhaustion") return(fit_mean_z(sh_exhaust_cols))
  if (axis_name == "DOM_Stem_minus_Myeloid") {
    a <- fit_mean_z(sh_immature_cols); b <- fit_mean_z(sh_myeloid_cols)
    d_tr <- a$tr - b$tr; d_te <- a$te - b$te
    m2 <- mean(d_tr); s2 <- sd(d_tr); if (!is.finite(s2) || s2 == 0) s2 <- 1
    return(list(tr = (d_tr - m2) / s2, te = (d_te - m2) / s2))
  }
  if (axis_name == "DOM_Aging_Inflam_PC1") {
    M_tr <- as.matrix(raw_df[tr_idx, sh_aging_cols, drop = FALSE])
    M_te <- as.matrix(raw_df[te_idx, sh_aging_cols, drop = FALSE])
    sdv <- apply(M_tr, 2, sd, na.rm = TRUE)
    keep <- is.finite(sdv) & sdv > 0
    pc <- prcomp(M_tr[, keep, drop = FALSE], center = TRUE, scale. = TRUE)
    s_tr <- pc$x[, 1]
    s_te <- as.numeric(predict(pc, newdata = M_te[, keep, drop = FALSE])[, 1])
    rm_tr <- rowMeans(scale(M_tr[, keep, drop = FALSE]))
    if (cor(s_tr, rm_tr) < 0) { s_tr <- -s_tr; s_te <- -s_te }
    m2 <- mean(s_tr); s2 <- sd(s_tr); if (!is.finite(s2) || s2 == 0) s2 <- 1
    return(list(tr = (s_tr - m2) / s2, te = (s_te - m2) / s2))
  }
  v_tr <- as.numeric(te_df[[axis_name]][tr_idx])
  v_te <- as.numeric(te_df[[axis_name]][te_idx])
  m2 <- mean(v_tr, na.rm = TRUE); s2 <- sd(v_tr, na.rm = TRUE)
  if (!is.finite(s2) || s2 == 0) s2 <- 1
  list(tr = (v_tr - m2) / s2, te = (v_te - m2) / s2)
}

transform_gerst_axis_infold <- function(axis_name, df, tr_idx, te_idx) {
  if (axis_name == "SIG_IMP_minus_EMK") {
    i_tr <- df$SIG_IMP_Immature_Stem[tr_idx]; i_te <- df$SIG_IMP_Immature_Stem[te_idx]
    e_tr <- df$SIG_EMK_Erythroid_Mega[tr_idx]; e_te <- df$SIG_EMK_Erythroid_Mega[te_idx]
    zi_tr <- (i_tr - mean(i_tr)) / sd(i_tr); zi_te <- (i_te - mean(i_tr)) / sd(i_tr)
    ze_tr <- (e_tr - mean(e_tr)) / sd(e_tr); ze_te <- (e_te - mean(e_tr)) / sd(e_tr)
    d_tr <- zi_tr - ze_tr; d_te <- zi_te - ze_te
    m2 <- mean(d_tr); s2 <- sd(d_tr); if (!is.finite(s2) || s2 == 0) s2 <- 1
    return(list(tr = (d_tr - m2) / s2, te = (d_te - m2) / s2))
  }
  if (axis_name == "DOM_Karimi_Aging_PC1") {
    M_tr <- as.matrix(df[tr_idx, ge_kss_cols, drop = FALSE])
    M_te <- as.matrix(df[te_idx, ge_kss_cols, drop = FALSE])
    sdv <- apply(M_tr, 2, sd, na.rm = TRUE); keep <- is.finite(sdv) & sdv > 0
    pc <- prcomp(M_tr[, keep, drop = FALSE], center = TRUE, scale. = TRUE)
    s_tr <- pc$x[, 1]; s_te <- as.numeric(predict(pc, newdata = M_te[, keep, drop = FALSE])[, 1])
    rm_tr <- rowMeans(scale(M_tr[, keep, drop = FALSE]))
    if (cor(s_tr, rm_tr) < 0) { s_tr <- -s_tr; s_te <- -s_te }
    m2 <- mean(s_tr); s2 <- sd(s_tr); if (!is.finite(s2) || s2 == 0) s2 <- 1
    return(list(tr = (s_tr - m2) / s2, te = (s_te - m2) / s2))
  }
  v_tr <- as.numeric(df[[axis_name]][tr_idx]); v_te <- as.numeric(df[[axis_name]][te_idx])
  m2 <- mean(v_tr, na.rm = TRUE); s2 <- sd(v_tr, na.rm = TRUE)
  if (!is.finite(s2) || s2 == 0) s2 <- 1
  list(tr = (v_tr - m2) / s2, te = (v_te - m2) / s2)
}

roc_auc <- function(y, score) {
  pos <- score[y == 1]; neg <- score[y == 0]
  if (length(pos) == 0 || length(neg) == 0) return(NA_real_)
  r <- rank(c(pos, neg), ties.method = "average")
  (sum(r[seq_along(pos)]) - length(pos) * (length(pos) + 1) / 2) / (length(pos) * length(neg))
}

cox_cindex <- function(time, status, lp) {
  ok <- is.finite(time) & time > 0 & is.finite(status) & is.finite(lp)
  if (sum(ok) < 5 || sum(status[ok] == 1) < 1) return(c(c = NA_real_, pairs = 0))
  cc <- concordance(Surv(time[ok], status[ok]) ~ lp[ok], reverse = TRUE)
  cnt <- cc$count
  pairs <- sum(cnt[c("concordant", "discordant", "tied.x", "tied.xy")], na.rm = TRUE)
  c(c = as.numeric(cc$concordance), pairs = as.numeric(pairs))
}

make_strat_folds <- function(ev, K = 5, seed = 1) {
  set.seed(seed)
  f <- integer(length(ev))
  for (lv in sort(unique(ev))) {
    idx <- sample(which(ev == lv))
    f[idx] <- rep(seq_len(K), length.out = length(idx))
  }
  f
}

# Strictly training-fold H0_train(t_hor) extraction (centered=FALSE matching reference="zero")
get_h0_at_t <- function(fit_cox, t_hor) {
  bh <- basehaz(fit_cox, centered = FALSE)
  idx <- findInterval(t_hor, bh$time)
  if (idx == 0) 0 else bh$hazard[idx]
}

# ==============================================================================
# 2. Unified Cox Single-Axis + Strict In-Fold H0_train(t) Risk Runner
# ==============================================================================
run_cox_single_cv_unified <- function(df, raw_tx_df, coh_type, tcol, ecol, axis_name, fold_mat, save_risk_horizons = NULL) {
  n <- nrow(df); R <- ncol(fold_mat); K <- max(fold_mat)
  lp0_mat <- matrix(NA_real_, n, R); lp1_mat <- matrix(NA_real_, n, R)
  wf_c0_rep <- numeric(R); wf_c1_rep <- numeric(R)
  pool_c0_rep <- numeric(R); pool_c1_rep <- numeric(R)

  r0_list <- list(); r1_list <- list()
  if (!is.null(save_risk_horizons)) {
    for (hh in as.character(save_risk_horizons)) {
      r0_list[[hh]] <- matrix(NA_real_, n, R)
      r1_list[[hh]] <- matrix(NA_real_, n, R)
    }
  }

  for (r in seq_len(R)) {
    lp0 <- numeric(n); lp1 <- numeric(n)
    num0 <- 0; num1 <- 0; den <- 0
    for (k in seq_len(K)) {
      tr_i <- which(fold_mat[, r] != k); te_i <- which(fold_mat[, r] == k)
      tf <- if (coh_type == "shio") transform_shio_axis_infold(axis_name, raw_tx_df, df, tr_i, te_i)
            else transform_gerst_axis_infold(axis_name, df, tr_i, te_i)
      dtr <- data.frame(tm = df[[tcol]][tr_i], ev = df[[ecol]][tr_i], ip = df$IPSSMscore_mean[tr_i], ax = tf$tr)
      dte <- data.frame(ip = df$IPSSMscore_mean[te_i], ax = tf$te)
      f0 <- coxph(Surv(tm, ev) ~ ip, data = dtr)
      f1 <- coxph(Surv(tm, ev) ~ ip + ax, data = dtr)
      p0 <- as.numeric(predict(f0, newdata = dte, type = "lp", reference = "zero"))
      p1 <- as.numeric(predict(f1, newdata = dte, type = "lp", reference = "zero"))
      lp0[te_i] <- p0; lp1[te_i] <- p1

      # Strictly training-fold H0_train(t) risks computed from the EXACT SAME fold fit!
      if (!is.null(save_risk_horizons)) {
        for (t_hor in save_risk_horizons) {
          hh <- as.character(t_hor)
          h0_0 <- get_h0_at_t(f0, t_hor)
          h0_1 <- get_h0_at_t(f1, t_hor)
          r0_list[[hh]][te_i, r] <- pmin(pmax(1 - exp(-h0_0 * exp(p0)), 1e-6), 1 - 1e-6)
          r1_list[[hh]][te_i, r] <- pmin(pmax(1 - exp(-h0_1 * exp(p1)), 1e-6), 1 - 1e-6)
        }
      }

      c0_k <- cox_cindex(df[[tcol]][te_i], df[[ecol]][te_i], p0)
      c1_k <- cox_cindex(df[[tcol]][te_i], df[[ecol]][te_i], p1)
      if (is.finite(c0_k["c"]) && is.finite(c1_k["c"]) && c0_k["pairs"] > 0) {
        num0 <- num0 + c0_k["c"] * c0_k["pairs"]
        num1 <- num1 + c1_k["c"] * c1_k["pairs"]
        den  <- den + c0_k["pairs"]
      }
    }
    lp0_mat[, r] <- lp0; lp1_mat[, r] <- lp1
    wf_c0_rep[r] <- if (den > 0) num0 / den else NA_real_
    wf_c1_rep[r] <- if (den > 0) num1 / den else NA_real_
    pool_c0_rep[r] <- cox_cindex(df[[tcol]], df[[ecol]], lp0)["c"]
    pool_c1_rep[r] <- cox_cindex(df[[tcol]], df[[ecol]], lp1)["c"]
  }
  stopifnot(all(is.finite(wf_c0_rep)), all(is.finite(wf_c1_rep)))
  lp0_avg <- rowMeans(lp0_mat); lp1_avg <- rowMeans(lp1_mat)
  risk_avg <- list()
  if (!is.null(save_risk_horizons)) {
    for (hh in as.character(save_risk_horizons)) {
      risk_avg[[hh]] <- list(r0 = rowMeans(r0_list[[hh]]), r1 = rowMeans(r1_list[[hh]]))
    }
  }
  list(
    fixed_raw_ipssm_C = unname(cox_cindex(df[[tcol]], df[[ecol]], df$IPSSMscore_mean)["c"]),
    wf_c0 = mean(wf_c0_rep), wf_c1 = mean(wf_c1_rep),
    wf_dc_rep = wf_c1_rep - wf_c0_rep,
    pool_c0_avg = unname(cox_cindex(df[[tcol]], df[[ecol]], lp0_avg)["c"]),
    pool_c1_avg = unname(cox_cindex(df[[tcol]], df[[ecol]], lp1_avg)["c"]),
    pool_dc_rep = pool_c1_rep - pool_c0_rep,
    lp0_avg = lp0_avg, lp1_avg = lp1_avg,
    risk_avg = risk_avg
  )
}

run_cox_id_grouped_bootstrap <- function(df, raw_tx_df, coh_type, tcol, ecol, axis_name, B = 200, seed = 41000) {
  set.seed(seed)
  n <- nrow(df)
  dc_wf <- rep(NA_real_, B); dc_pool <- rep(NA_real_, B)
  for (b in seq_len(B)) {
    idx_b <- sample.int(n, n, replace = TRUE)
    if (sum(df[[ecol]][idx_b] == 1) < 5) next
    uniq_ids <- unique(idx_b)
    uniq_ev  <- df[[ecol]][uniq_ids]
    u_folds  <- make_strat_folds(uniq_ev, K = 5, seed = seed + b)
    id_to_f  <- setNames(u_folds, as.character(uniq_ids))
    f_b      <- as.integer(id_to_f[as.character(idx_b)])
    d_b      <- df[idx_b, , drop = FALSE]
    r_b      <- if (!is.null(raw_tx_df)) raw_tx_df[idx_b, , drop = FALSE] else NULL

    lp0 <- rep(NA_real_, n); lp1 <- rep(NA_real_, n)
    num0 <- 0; num1 <- 0; den <- 0
    ok_b <- TRUE
    for (k in 1:5) {
      tr_i <- which(f_b != k); te_i <- which(f_b == k)
      if (length(te_i) < 3 || sum(d_b[[ecol]][tr_i] == 1) < 3) { ok_b <- FALSE; break }
      tf <- tryCatch(
        if (coh_type == "shio") transform_shio_axis_infold(axis_name, r_b, d_b, tr_i, te_i)
        else transform_gerst_axis_infold(axis_name, d_b, tr_i, te_i),
        error = function(e) NULL
      )
      if (is.null(tf) || any(!is.finite(tf$tr)) || any(!is.finite(tf$te))) { ok_b <- FALSE; break }
      dtr <- data.frame(tm = d_b[[tcol]][tr_i], ev = d_b[[ecol]][tr_i], ip = d_b$IPSSMscore_mean[tr_i], ax = tf$tr)
      dte <- data.frame(ip = d_b$IPSSMscore_mean[te_i], ax = tf$te)
      f0 <- tryCatch(coxph(Surv(tm, ev) ~ ip, data = dtr), error = function(e) NULL)
      f1 <- tryCatch(coxph(Surv(tm, ev) ~ ip + ax, data = dtr), error = function(e) NULL)
      if (is.null(f0) || is.null(f1)) { ok_b <- FALSE; break }
      p0 <- as.numeric(predict(f0, newdata = dte, type = "lp", reference = "zero"))
      p1 <- as.numeric(predict(f1, newdata = dte, type = "lp", reference = "zero"))
      lp0[te_i] <- p0; lp1[te_i] <- p1
      c0_k <- cox_cindex(d_b[[tcol]][te_i], d_b[[ecol]][te_i], p0)
      c1_k <- cox_cindex(d_b[[tcol]][te_i], d_b[[ecol]][te_i], p1)
      if (is.finite(c0_k["c"]) && is.finite(c1_k["c"]) && c0_k["pairs"] > 0) {
        num0 <- num0 + c0_k["c"] * c0_k["pairs"]
        num1 <- num1 + c1_k["c"] * c1_k["pairs"]
        den  <- den + c0_k["pairs"]
      }
    }
    if (ok_b && den > 0) {
      dc_wf[b] <- (num1 - num0) / den
      dc_pool[b] <- cox_cindex(d_b[[tcol]], d_b[[ecol]], lp1)["c"] - cox_cindex(d_b[[tcol]], d_b[[ecol]], lp0)["c"]
    }
  }
  dc_wf <- dc_wf[is.finite(dc_wf)]; dc_pool <- dc_pool[is.finite(dc_pool)]
  list(
    n_valid = as.integer(length(dc_wf)),
    wf_lo = as.numeric(quantile(dc_wf, 0.025)),
    wf_hi = as.numeric(quantile(dc_wf, 0.975)),
    pool_lo = as.numeric(quantile(dc_pool, 0.025)),
    pool_hi = as.numeric(quantile(dc_pool, 0.975))
  )
}

cond_boot_dc <- function(tm, ev, lp0, lp1, B = 400, seed = 55) {
  set.seed(seed)
  n <- length(tm); ds <- numeric(B)
  for (b in seq_len(B)) {
    ii <- sample.int(n, n, replace = TRUE)
    ds[b] <- cox_cindex(tm[ii], ev[ii], lp1[ii])["c"] - cox_cindex(tm[ii], ev[ii], lp0[ii])["c"]
  }
  ds <- ds[is.finite(ds)]
  c(lo = as.numeric(quantile(ds, 0.025)), hi = as.numeric(quantile(ds, 0.975)))
}

# Exact Nested Ridge Cox runner (EXACT 27.R feature sets & seeds; zero splicing!)
run_cox_nested_ridge_cv <- function(df, raw_tx_df, coh_type, tcol, ecol, feat_cols, fold_mat, seed_base = 61000) {
  n <- nrow(df); R <- ncol(fold_mat); K <- max(fold_mat)
  lp0_mat <- matrix(NA_real_, n, R); lp1_mat <- matrix(NA_real_, n, R)
  wf_c0_rep <- numeric(R); wf_c1_rep <- numeric(R)
  pool_c0_rep <- numeric(R); pool_c1_rep <- numeric(R)
  n_total_folds <- R * K; n_fail <- 0L
  lambdas <- numeric(0); fold_events <- integer(0)

  for (r in seq_len(R)) {
    lp0 <- rep(NA_real_, n); lp1 <- rep(NA_real_, n)
    num0 <- 0; num1 <- 0; den <- 0
    for (k in seq_len(K)) {
      tr_i <- which(fold_mat[, r] != k); te_i <- which(fold_mat[, r] == k)
      ev_tr <- sum(df[[ecol]][tr_i] == 1)
      fold_events <- c(fold_events, ev_tr)
      dtr0 <- data.frame(tm = df[[tcol]][tr_i], ev = df[[ecol]][tr_i], ip = df$IPSSMscore_mean[tr_i])
      f0 <- coxph(Surv(tm, ev) ~ ip, data = dtr0)
      p0 <- as.numeric(predict(f0, newdata = data.frame(ip = df$IPSSMscore_mean[te_i]), type = "lp", reference = "zero"))
      lp0[te_i] <- p0

      X_src <- if (coh_type == "shio") raw_tx_df[, feat_cols, drop = FALSE] else df[, feat_cols, drop = FALSE]
      X_tr <- as.matrix(X_src[tr_i, , drop = FALSE]); X_te <- as.matrix(X_src[te_i, , drop = FALSE])
      mu <- colMeans(X_tr, na.rm = TRUE); sdv <- apply(X_tr, 2, sd, na.rm = TRUE)
      keep <- is.finite(sdv) & sdv > 0
      X_tr <- scale(X_tr[, keep, drop = FALSE], center = mu[keep], scale = sdv[keep])
      X_te <- scale(X_te[, keep, drop = FALSE], center = mu[keep], scale = sdv[keep])
      X_tr[!is.finite(X_tr)] <- 0; X_te[!is.finite(X_te)] <- 0

      M_tr <- cbind(IPSSM = df$IPSSMscore_mean[tr_i], X_tr)
      M_te <- cbind(IPSSM = df$IPSSMscore_mean[te_i], X_te)
      pf <- c(0, rep(1, ncol(X_tr)))
      y_tr <- Surv(df[[tcol]][tr_i], df[[ecol]][tr_i])
      set.seed(seed_base + r * 10 + k)
      fit_cv <- tryCatch(
        cv.glmnet(M_tr, y_tr, family = "cox", alpha = 0, nfolds = min(5, ev_tr), penalty.factor = pf),
        error = function(e) NULL
      )
      if (is.null(fit_cv) || !is.finite(fit_cv$lambda.min)) {
        n_fail <- n_fail + 1L
        lp1[te_i] <- NA_real_
      } else {
        lambdas <- c(lambdas, fit_cv$lambda.min)
        p1 <- as.numeric(predict(fit_cv, newx = M_te, s = "lambda.min", type = "link"))
        lp1[te_i] <- p1
        c0_k <- cox_cindex(df[[tcol]][te_i], df[[ecol]][te_i], p0)
        c1_k <- cox_cindex(df[[tcol]][te_i], df[[ecol]][te_i], p1)
        if (is.finite(c0_k["c"]) && is.finite(c1_k["c"]) && c0_k["pairs"] > 0) {
          num0 <- num0 + c0_k["c"] * c0_k["pairs"]
          num1 <- num1 + c1_k["c"] * c1_k["pairs"]
          den  <- den + c0_k["pairs"]
        }
      }
    }
    lp0_mat[, r] <- lp0; lp1_mat[, r] <- lp1
    wf_c0_rep[r] <- if (den > 0) num0 / den else NA_real_
    wf_c1_rep[r] <- if (den > 0) num1 / den else NA_real_
    pool_c0_rep[r] <- cox_cindex(df[[tcol]], df[[ecol]], lp0)["c"]
    pool_c1_rep[r] <- if (all(is.finite(lp1))) cox_cindex(df[[tcol]], df[[ecol]], lp1)["c"] else NA_real_
  }
  stopifnot(n_fail == 0L, all(is.finite(wf_c0_rep)), all(is.finite(wf_c1_rep)))
  lp0_avg <- rowMeans(lp0_mat); lp1_avg <- rowMeans(lp1_mat)
  list(
    fixed_raw_ipssm_C = unname(cox_cindex(df[[tcol]], df[[ecol]], df$IPSSMscore_mean)["c"]),
    wf_c0 = mean(wf_c0_rep), wf_c1 = mean(wf_c1_rep),
    wf_dc_rep = wf_c1_rep - wf_c0_rep,
    pool_c0_avg = unname(cox_cindex(df[[tcol]], df[[ecol]], lp0_avg)["c"]),
    pool_c1_avg = unname(cox_cindex(df[[tcol]], df[[ecol]], lp1_avg)["c"]),
    pool_dc_rep = pool_c1_rep - pool_c0_rep,
    n_total_folds = n_total_folds, n_fail = n_fail,
    lambda_med = signif(median(lambdas), 3),
    fold_ev_min = min(fold_events), fold_ev_med = median(fold_events),
    lp0_avg = lp0_avg, lp1_avg = lp1_avg
  )
}

# ==============================================================================
# 3. Run ALL 4 Cox Cohorts (29 Rows) + Capture Exact In-Fold H0(t) Predictions
# ==============================================================================
gerst_11sig_exact <- c(
  "SIG_EMK_Erythroid_Mega", "SIG_IMP_Immature_Stem", "SIG_Myeloid_GMP", "SIG_Proliferation_CellCycle",
  "SIG_IFN_AntigenPres", "SIG_Inflam_NFkB_SASP", "SIG_Immune_Checkpoint_Exhaust", "SIG_Hypoxia_Glycolysis",
  "SIG_OxPhos_Mito", "SIG_DNA_Damage_TP53", "SIG_LSC17_fixed"
)
stopifnot(length(gerst_11sig_exact) == 11, "SIG_Myeloid_GMP" %in% gerst_11sig_exact,
          all(gerst_11sig_exact %in% colnames(ge_mm)))

cox_bench_specs <- list(
  list(name = "Shiozawa_PureNonOv_LFS", df = sh_lfs, raw = sh_lfs_raw, type = "shio", tc = "LFS_YEARS", ec = "LFS_STATUS",
       axes = c("DOM_Mature_Myeloid", "DOM_Stem_Progenitor", "DOM_Stem_minus_Myeloid", "DOM_Tcell_Effector_TIS",
                "TE_LTR_log2", "TE_LINE_log2", "DOM_Aging_Inflam_PC1"),
       core_boot = c("DOM_Mature_Myeloid", "DOM_Stem_Progenitor", "TE_LTR_log2"),
       cal_axis = "DOM_Mature_Myeloid",
       ridge_cols = sh_tx_cols, ridge_lbl = "Nested_Ridge_65Tx"),
  list(name = "Shiozawa_PureNonOv_OS",  df = sh_os,  raw = sh_os_raw,  type = "shio", tc = "OS_YEARS",  ec = "OS_STATUS",
       axes = c("DOM_Mature_Myeloid", "DOM_Stem_Progenitor", "DOM_Tcell_Effector_TIS",
                "TE_LTR_log2", "TE_LINE_log2", "DOM_Aging_Inflam_PC1"),
       core_boot = c("DOM_Mature_Myeloid", "TE_LTR_log2", "TE_LINE_log2"),
       cal_axis = "TE_LTR_log2",
       ridge_cols = sh_tx_cols, ridge_lbl = "Nested_Ridge_65Tx"),
  list(name = "Gerstung_PureNonOv_LFS", df = ge_lfs, raw = NULL,       type = "gerst", tc = "LFS_YEARS", ec = "LFS_STATUS",
       axes = c("SIG_EMK_Erythroid_Mega", "SIG_IMP_Immature_Stem", "SIG_IMP_minus_EMK", "SIG_IFN_AntigenPres",
                "SIG_Proliferation_CellCycle", "SIG_LSC17_fixed", "DOM_Karimi_Aging_PC1"),
       core_boot = c("SIG_EMK_Erythroid_Mega", "SIG_IMP_minus_EMK"),
       cal_axis = "SIG_EMK_Erythroid_Mega",
       ridge_cols = gerst_11sig_exact, ridge_lbl = "Nested_Ridge_11Sig"),
  list(name = "Gerstung_PureNonOv_OS",  df = ge_os,  raw = NULL,       type = "gerst", tc = "OS_YEARS",  ec = "OS_STATUS",
       axes = c("SIG_EMK_Erythroid_Mega", "SIG_IMP_minus_EMK", "SIG_IFN_AntigenPres",
                "SIG_LSC17_fixed", "DOM_Karimi_Aging_PC1"),
       core_boot = c("SIG_EMK_Erythroid_Mega", "SIG_IFN_AntigenPres"),
       cal_axis = NULL,
       ridge_cols = gerst_11sig_exact, ridge_lbl = "Nested_Ridge_11Sig")
)

oof_raw <- list()
cox_art_rows <- list()
ridge_diag_rows <- list()
cal_inputs <- list()

for (idx_s in seq_along(cox_bench_specs)) {
  sp <- cox_bench_specs[[idx_s]]
  fm <- folds_list[[sp$name]]
  cat(sprintf("\n--- Running %s (n=%d, ev=%d) ---\n", sp$name, nrow(sp$df), sum(sp$df[[sp$ec]] == 1)))

  if (!CAL_ONLY) {
    rd <- run_cox_nested_ridge_cv(sp$df, sp$raw, sp$type, sp$tc, sp$ec, sp$ridge_cols, fm, seed_base = 60000 + idx_s * 1000)
  } else {
    rd <- NULL
  }
  if (!CAL_ONLY) {
  rd_wf_delta   <- rd$wf_c1 - rd$wf_c0
  rd_pool_delta <- rd$pool_c1_avg - rd$pool_c0_avg
  stopifnot(abs(rd_wf_delta - mean(rd$wf_dc_rep)) < 1e-12)

  rd_qs <- as.numeric(quantile(rd$wf_dc_rep, probs = c(0.25, 0.50, 0.75)))
  ridge_diag_rows[[length(ridge_diag_rows) + 1]] <- data.frame(
    cohort_endpoint = sp$name, model = sp$ridge_lbl, n = nrow(sp$df), events = sum(sp$df[[sp$ec]] == 1),
    n_predictors = length(sp$ridge_cols),
    feature_set_hash = if (length(sp$ridge_cols) <= 15) paste(sp$ridge_cols, collapse = ";") else "ALL_65_SHIOZAWA_TRANSCRIPTOME_SCORES",
    n_outer_folds = rd$n_total_folds, n_glmnet_fail = rd$n_fail,
    fold_train_events_min = rd$fold_ev_min, fold_train_events_med = rd$fold_ev_med,
    lambda_min_median = rd$lambda_med,
    wf_dC_mean = round(rd_wf_delta, 4),
    wf_dC_q25 = round(rd_qs[1], 4), wf_dC_median = round(rd_qs[2], 4), wf_dC_q75 = round(rd_qs[3], 4),
    wf_dC_IQR = round(IQR(rd$wf_dc_rep), 4),
    wf_pct_rep_pos = round(100 * mean(rd$wf_dc_rep > 0), 1),
    pool_dC_avg = round(rd_pool_delta, 4),
    stringsAsFactors = FALSE
  )
  cb_rd <- cond_boot_dc(sp$df[[sp$tc]], sp$df[[sp$ec]], rd$lp0_avg, rd$lp1_avg, B = 400, seed = 700 + idx_s)

  oof_raw[[length(oof_raw) + 1]] <- list(
    cohort_endpoint = sp$name, metric_type = "C-index", model_class = "Nested_Ridge", model_name = sp$ridge_lbl,
    n = nrow(sp$df), events = sum(sp$df[[sp$ec]] == 1), repeats_folds = "20x5",
    fixed_raw_base = rd$fixed_raw_ipssm_C,
    wf_base = rd$wf_c0, wf_new = rd$wf_c1, wf_delta = rd_wf_delta,
    wf_rep_q25 = rd_qs[1], wf_rep_med = rd_qs[2], wf_rep_q75 = rd_qs[3], wf_rep_IQR = IQR(rd$wf_dc_rep),
    wf_pct_rep_pos = 100 * mean(rd$wf_dc_rep > 0),
    pool_base = rd$pool_c0_avg, pool_new = rd$pool_c1_avg, pool_delta = rd_pool_delta,
    cond_boot_lo = unname(cb_rd["lo"]), cond_boot_hi = unname(cb_rd["hi"]),
    idgrp_boot_wf_lo = NA_real_, idgrp_boot_wf_hi = NA_real_,
    idgrp_boot_pool_lo = NA_real_, idgrp_boot_pool_hi = NA_real_,
    n_boot_valid = NA_integer_,
    paired_vs_ridge_wf_delta = 0.0
  )
  } # end if (!CAL_ONLY) for Ridge

  for (j in seq_along(sp$axes)) {
    ax <- sp$axes[j]
    horiz <- if (!is.null(sp$cal_axis) && ax == sp$cal_axis) c(2, 3) else NULL
    if (CAL_ONLY && is.null(horiz)) next
    res <- run_cox_single_cv_unified(sp$df, sp$raw, sp$type, sp$tc, sp$ec, ax, fm, save_risk_horizons = horiz)
    if (!is.null(horiz)) {
      cal_inputs[[paste0(sp$name, "__", ax)]] <- list(
        df = sp$df, tc = sp$tc, ec = sp$ec,
        lp0_avg = res$lp0_avg, lp1_avg = res$lp1_avg,
        risk_avg = res$risk_avg
      )
    }
    if (CAL_ONLY) next

    ax_wf_delta   <- res$wf_c1 - res$wf_c0
    ax_pool_delta <- res$pool_c1_avg - res$pool_c0_avg
    paired_vs_rd  <- mean(res$wf_dc_rep - rd$wf_dc_rep)
    # EXACT UNROUNDED IDENTITIES (zero drift guaranteed!)
    stopifnot(abs(ax_wf_delta - mean(res$wf_dc_rep)) < 1e-12)
    stopifnot(abs(paired_vs_rd - (ax_wf_delta - rd_wf_delta)) < 1e-12)

    qs <- as.numeric(quantile(res$wf_dc_rep, probs = c(0.25, 0.50, 0.75)))
    cb <- cond_boot_dc(sp$df[[sp$tc]], sp$df[[sp$ec]], res$lp0_avg, res$lp1_avg, B = 400, seed = 800 + idx_s * 50 + j)
    ib <- if (ax %in% sp$core_boot) {
      run_cox_id_grouped_bootstrap(sp$df, sp$raw, sp$type, sp$tc, sp$ec, ax, B = 200, seed = 41000 + idx_s * 500 + j * 10)
    } else list(n_valid = NA_integer_, wf_lo = NA_real_, wf_hi = NA_real_, pool_lo = NA_real_, pool_hi = NA_real_)

    m_cls <- if (ax %in% c("SIG_LSC17_fixed", "DOM_Aging_Inflam_PC1", "DOM_Karimi_Aging_PC1")) "External_Comparator" else "Single_Axis"

    oof_raw[[length(oof_raw) + 1]] <- list(
      cohort_endpoint = sp$name, metric_type = "C-index", model_class = m_cls, model_name = ax,
      n = nrow(sp$df), events = sum(sp$df[[sp$ec]] == 1), repeats_folds = "20x5",
      fixed_raw_base = res$fixed_raw_ipssm_C,
      wf_base = res$wf_c0, wf_new = res$wf_c1, wf_delta = ax_wf_delta,
      wf_rep_q25 = qs[1], wf_rep_med = qs[2], wf_rep_q75 = qs[3], wf_rep_IQR = IQR(res$wf_dc_rep),
      wf_pct_rep_pos = 100 * mean(res$wf_dc_rep > 0),
      pool_base = res$pool_c0_avg, pool_new = res$pool_c1_avg, pool_delta = ax_pool_delta,
      cond_boot_lo = unname(cb["lo"]), cond_boot_hi = unname(cb["hi"]),
      idgrp_boot_wf_lo = ib$wf_lo, idgrp_boot_wf_hi = ib$wf_hi,
      idgrp_boot_pool_lo = ib$pool_lo, idgrp_boot_pool_hi = ib$pool_hi,
      n_boot_valid = ib$n_valid,
      paired_vs_ridge_wf_delta = paired_vs_rd
    )

    cox_art_rows[[length(cox_art_rows) + 1]] <- data.frame(
      cohort_endpoint = sp$name, model_name = ax, n = nrow(sp$df), events = sum(sp$df[[sp$ec]] == 1),
      fixed_raw_IPSSM_C = round(res$fixed_raw_ipssm_C, 4),
      within_fold_base_C = round(res$wf_c0, 4), pooled_OOF_base_C = round(res$pool_c0_avg, 4),
      base_pool_minus_wf = round(res$pool_c0_avg - res$wf_c0, 4),
      within_fold_new_C = round(res$wf_c1, 4), pooled_OOF_new_C = round(res$pool_c1_avg, 4),
      within_fold_dC = round(ax_wf_delta, 4), pooled_OOF_dC = round(ax_pool_delta, 4),
      dC_pool_minus_wf = round(ax_pool_delta - ax_wf_delta, 4),
      stringsAsFactors = FALSE
    )

    if (!is.null(horiz)) {
      cal_inputs[[paste0(sp$name, "__", ax)]] <- list(
        df = sp$df, tc = sp$tc, ec = sp$ec,
        lp0_avg = res$lp0_avg, lp1_avg = res$lp1_avg,
        risk_avg = res$risk_avg
      )
    }
  }
}

# ==============================================================================
# 4. Run TRIAGE Pure MDS (n=166, 6 Models) on Exact Saved 20x5 Folds
# ==============================================================================
cat("\n--- Running TRIAGE_PureMDS_166 (n=166, ev=30) ---\n")
mut_cols <- paste0("m_", c("SF3B1", "SRSF2", "U2AF1", "TET2", "DNMT3A", "ASXL1", "RUNX1", "IDH1", "IDH2", "EZH2"))
y_tr <- as.integer(tr_p$y_prog)
X0_all <- as.matrix(tr_p[, c("is_RAEB1", mut_cols), drop = FALSE])
fm_tr <- folds_list$TRIAGE_PureMDS_166
emp_auc_r1 <- roc_auc(y_tr, tr_p$is_RAEB1)

p0_tr_mat <- matrix(NA_real_, nrow(tr_p), R_REP)
wf_auc0_tr <- numeric(R_REP)
tr_nfail_base <- 0L
tr_lam_base <- numeric(0)
tr_fold_ev <- integer(0)

for (r in seq_len(R_REP)) {
  p0 <- numeric(nrow(tr_p)); fa0 <- numeric(K_FOLD)
  for (k in seq_len(K_FOLD)) {
    ti <- fm_tr[, r] != k; te <- fm_tr[, r] == k
    tr_fold_ev <- c(tr_fold_ev, sum(y_tr[ti] == 1))
    set.seed(90000 + r * 10 + k)
    cv0 <- tryCatch(cv.glmnet(X0_all[ti, , drop = FALSE], y_tr[ti], family = "binomial", alpha = 0, nfolds = 5,
                              penalty.factor = c(0, rep(1, length(mut_cols)))), error = function(e) NULL)
    if (is.null(cv0)) { tr_nfail_base <- tr_nfail_base + 1L; p0[te] <- mean(y_tr[ti]) }
    else {
      tr_lam_base <- c(tr_lam_base, cv0$lambda.min)
      p0[te] <- as.numeric(predict(cv0, newx = X0_all[te, , drop = FALSE], s = "lambda.min", type = "response"))
    }
    fa0[k] <- roc_auc(y_tr[te], p0[te])
  }
  p0_tr_mat[, r] <- p0; wf_auc0_tr[r] <- mean(fa0, na.rm = TRUE)
}
stopifnot(tr_nfail_base == 0L)
p0_tr_avg <- rowMeans(p0_tr_mat)

ridge_diag_rows[[length(ridge_diag_rows) + 1]] <- data.frame(
  cohort_endpoint = "TRIAGE_PureMDS_166", model = "Base_RAEB1_plus_10Mut_Ridge", n = nrow(tr_p), events = sum(y_tr == 1),
  n_predictors = 1L + length(mut_cols), feature_set_hash = "is_RAEB1+10Mut",
  n_outer_folds = R_REP * K_FOLD, n_glmnet_fail = tr_nfail_base,
  fold_train_events_min = min(tr_fold_ev), fold_train_events_med = median(tr_fold_ev),
  lambda_min_median = signif(median(tr_lam_base), 3),
  wf_dC_mean = 0.0, wf_dC_q25 = 0.0, wf_dC_median = 0.0, wf_dC_q75 = 0.0, wf_dC_IQR = 0.0,
  wf_pct_rep_pos = NA_real_, pool_dC_avg = 0.0, stringsAsFactors = FALSE
)

cond_boot_dauc <- function(y, p0, p1, B = 400, seed = 88) {
  set.seed(seed); n <- length(y); ds <- numeric(B)
  for (b in seq_len(B)) {
    ii <- sample.int(n, n, replace = TRUE)
    ds[b] <- roc_auc(y[ii], p1[ii]) - roc_auc(y[ii], p0[ii])
  }
  ds <- ds[is.finite(ds)]
  c(lo = as.numeric(quantile(ds, 0.025)), hi = as.numeric(quantile(ds, 0.975)))
}

# ID-grouped inner-CV + outer-CV full-pipeline bootstrap for TRIAGE (zero inner/outer ID leakage!)
run_triage_id_grouped_bootstrap <- function(tx_col, B = 200, seed = 48000) {
  set.seed(seed); n <- nrow(tr_p)
  da_wf <- rep(NA_real_, B); da_pool <- rep(NA_real_, B)
  for (b in seq_len(B)) {
    idx_b <- sample.int(n, n, replace = TRUE)
    yb <- y_tr[idx_b]
    if (sum(yb == 1) < 6) next
    uniq_ids <- unique(idx_b)
    u_f <- make_strat_folds(y_tr[uniq_ids], K = 5, seed = seed + b)
    fb <- as.integer(setNames(u_f, as.character(uniq_ids))[as.character(idx_b)])
    X0b <- X0_all[idx_b, , drop = FALSE]; xtb <- tr_p[[tx_col]][idx_b]
    p0b <- numeric(n); p1b <- numeric(n); fa0 <- numeric(5); fa1 <- numeric(5)
    ok_b <- TRUE
    for (k in 1:5) {
      ti <- which(fb != k); te <- which(fb == k)
      if (sum(yb[ti] == 1) < 4 || sum(yb[te] == 1) < 1 || sum(yb[te] == 0) < 1) { ok_b <- FALSE; break }
      # ID-grouped inner 5-fold assignment so duplicate bootstrap IDs never split inside cv.glmnet!
      u_tr <- unique(idx_b[ti])
      if (length(u_tr) < 10) { ok_b <- FALSE; break }
      in_u_f <- make_strat_folds(y_tr[u_tr], K = 5, seed = seed + b * 100 + k)
      in_foldid <- as.integer(setNames(in_u_f, as.character(u_tr))[as.character(idx_b[ti])])
      if (length(unique(in_foldid)) < 3) { ok_b <- FALSE; break }
      set.seed(seed + b * 10 + k)
      cv0 <- tryCatch(cv.glmnet(X0b[ti, , drop = FALSE], yb[ti], family = "binomial", alpha = 0,
                                foldid = in_foldid, penalty.factor = c(0, rep(1, length(mut_cols)))),
                      error = function(e) NULL)
      mu <- mean(xtb[ti]); sdv <- sd(xtb[ti]); if (!is.finite(sdv) || sdv == 0) sdv <- 1
      X1_ti <- cbind(X0b[ti, , drop = FALSE], tx = (xtb[ti] - mu) / sdv)
      X1_te <- cbind(X0b[te, , drop = FALSE], tx = (xtb[te] - mu) / sdv)
      cv1 <- tryCatch(cv.glmnet(X1_ti, yb[ti], family = "binomial", alpha = 0,
                                foldid = in_foldid, penalty.factor = c(0, rep(1, length(mut_cols)), 0)),
                      error = function(e) NULL)
      if (is.null(cv0) || is.null(cv1)) { ok_b <- FALSE; break }
      p0b[te] <- as.numeric(predict(cv0, newx = X0b[te, , drop = FALSE], s = "lambda.min", type = "response"))
      p1b[te] <- as.numeric(predict(cv1, newx = X1_te, s = "lambda.min", type = "response"))
      fa0[k] <- roc_auc(yb[te], p0b[te]); fa1[k] <- roc_auc(yb[te], p1b[te])
    }
    if (ok_b && all(is.finite(fa0)) && all(is.finite(fa1))) {
      da_wf[b] <- mean(fa1 - fa0)
      da_pool[b] <- roc_auc(yb, p1b) - roc_auc(yb, p0b)
    }
  }
  da_wf <- da_wf[is.finite(da_wf)]; da_pool <- da_pool[is.finite(da_pool)]
  list(
    n_valid = as.integer(length(da_wf)),
    wf_lo = as.numeric(quantile(da_wf, 0.025)), wf_hi = as.numeric(quantile(da_wf, 0.975)),
    pool_lo = as.numeric(quantile(da_pool, 0.025)), pool_hi = as.numeric(quantile(da_pool, 0.975))
  )
}

tr_models <- list(
  list(lbl = "SIG_IMP_Immature_Stem", cols = c("SIG_IMP_Immature_Stem"), cls = "Single_Axis", do_boot = TRUE),
  list(lbl = "SIG_Tcell_Effector_TIS", cols = c("SIG_Tcell_Effector_TIS"), cls = "Single_Axis", do_boot = TRUE),
  list(lbl = "SIG_EMK_Erythroid_Mega", cols = c("SIG_EMK_Erythroid_Mega"), cls = "Single_Axis", do_boot = FALSE),
  list(lbl = "SIG_IMP_minus_EMK", cols = c("SIG_IMP_minus_EMK"), cls = "Single_Axis", do_boot = FALSE),
  list(lbl = "2Axis_IMP_plus_TIS", cols = c("SIG_IMP_Immature_Stem", "SIG_Tcell_Effector_TIS"), cls = "Two_Axis", do_boot = FALSE),
  list(lbl = "SIG_LSC17_fixed", cols = c("SIG_LSC17_fixed"), cls = "External_Comparator", do_boot = FALSE)
)

tr_p1_imp <- NULL
for (idx_t in seq_along(tr_models)) {
  tm <- tr_models[[idx_t]]
  if (CAL_ONLY && tm$lbl != "SIG_IMP_Immature_Stem") next
  p1_mat <- matrix(NA_real_, nrow(tr_p), R_REP)
  wf_auc1 <- numeric(R_REP)
  for (r in seq_len(R_REP)) {
    p1 <- numeric(nrow(tr_p)); fa1 <- numeric(K_FOLD)
    for (k in seq_len(K_FOLD)) {
      ti <- fm_tr[, r] != k; te <- fm_tr[, r] == k
      # Compute SIG_IMP_minus_EMK strictly inside training fold!
      if (identical(tm$cols, "SIG_IMP_minus_EMK")) {
        i_tr <- tr_p$SIG_IMP_Immature_Stem[ti]; i_te <- tr_p$SIG_IMP_Immature_Stem[te]
        e_tr <- tr_p$SIG_EMK_Erythroid_Mega[ti]; e_te <- tr_p$SIG_EMK_Erythroid_Mega[te]
        d_tr <- (i_tr - mean(i_tr)) / sd(i_tr) - (e_tr - mean(e_tr)) / sd(e_tr)
        d_te <- (i_te - mean(i_tr)) / sd(i_tr) - (e_te - mean(e_tr)) / sd(e_tr)
        X1_tr <- cbind(X0_all[ti, , drop = FALSE], tx = (d_tr - mean(d_tr)) / sd(d_tr))
        X1_te <- cbind(X0_all[te, , drop = FALSE], tx = (d_te - mean(d_tr)) / sd(d_tr))
      } else {
        Xtx_tr <- as.matrix(tr_p[ti, tm$cols, drop = FALSE])
        Xtx_te <- as.matrix(tr_p[te, tm$cols, drop = FALSE])
        mu <- colMeans(Xtx_tr); sdv <- apply(Xtx_tr, 2, sd); sdv[sdv == 0] <- 1
        X1_tr <- cbind(X0_all[ti, , drop = FALSE], scale(Xtx_tr, center = mu, scale = sdv))
        X1_te <- cbind(X0_all[te, , drop = FALSE], scale(Xtx_te, center = mu, scale = sdv))
      }
      set.seed(95000 + r * 10 + k)
      cv1 <- cv.glmnet(X1_tr, y_tr[ti], family = "binomial", alpha = 0, nfolds = 5,
                       penalty.factor = c(0, rep(1, length(mut_cols)), rep(0, length(tm$cols))))
      p1[te] <- as.numeric(predict(cv1, newx = X1_te, s = "lambda.min", type = "response"))
      fa1[k] <- roc_auc(y_tr[te], p1[te])
    }
    p1_mat[, r] <- p1; wf_auc1[r] <- mean(fa1, na.rm = TRUE)
  }
  p1_avg <- rowMeans(p1_mat)
  if (tm$lbl == "SIG_IMP_Immature_Stem") tr_p1_imp <- p1_avg
  if (CAL_ONLY) next

  d_rep <- wf_auc1 - wf_auc0_tr
  wf_b <- mean(wf_auc0_tr); wf_n <- mean(wf_auc1); wf_d <- wf_n - wf_b
  stopifnot(abs(wf_d - mean(d_rep)) < 1e-12)
  pl_b <- roc_auc(y_tr, p0_tr_avg); pl_n <- roc_auc(y_tr, p1_avg); pl_d <- pl_n - pl_b
  qs <- as.numeric(quantile(d_rep, probs = c(0.25, 0.50, 0.75)))
  cb <- cond_boot_dauc(y_tr, p0_tr_avg, p1_avg, B = 400, seed = 99)
  ib <- if (tm$do_boot) run_triage_id_grouped_bootstrap(tm$cols[1], B = 200, seed = 48000 + idx_t * 500)
        else list(n_valid = NA_integer_, wf_lo = NA_real_, wf_hi = NA_real_, pool_lo = NA_real_, pool_hi = NA_real_)

  oof_raw[[length(oof_raw) + 1]] <- list(
    cohort_endpoint = "TRIAGE_PureMDS_166", metric_type = "AUC", model_class = tm$cls, model_name = tm$lbl,
    n = nrow(tr_p), events = sum(y_tr == 1), repeats_folds = "20x5",
    fixed_raw_base = emp_auc_r1,
    wf_base = wf_b, wf_new = wf_n, wf_delta = wf_d,
    wf_rep_q25 = qs[1], wf_rep_med = qs[2], wf_rep_q75 = qs[3], wf_rep_IQR = IQR(d_rep),
    wf_pct_rep_pos = 100 * mean(d_rep > 0),
    pool_base = pl_b, pool_new = pl_n, pool_delta = pl_d,
    cond_boot_lo = unname(cb["lo"]), cond_boot_hi = unname(cb["hi"]),
    idgrp_boot_wf_lo = ib$wf_lo, idgrp_boot_wf_hi = ib$wf_hi,
    idgrp_boot_pool_lo = ib$pool_lo, idgrp_boot_pool_hi = ib$pool_hi,
    n_boot_valid = ib$n_valid,
    paired_vs_ridge_wf_delta = NA_real_
  )
}

# ==============================================================================
# 5. HARD UNROUNDED IDENTITY ASSERTIONS & Export 18 / 18b / 17
# ==============================================================================
if (!CAL_ONLY) {
cat("\n--- Checking Hard Unrounded Identity Assertions across all 35 OOF rows ---\n")
stopifnot(length(oof_raw) == 35L)
for (rec in oof_raw) {
  stopifnot(abs(rec$wf_delta - (rec$wf_new - rec$wf_base)) < 1e-12)
  stopifnot(abs(rec$pool_delta - (rec$pool_new - rec$pool_base)) < 1e-12)
  stopifnot(rec$wf_rep_q25 <= rec$wf_rep_med + 1e-12, rec$wf_rep_med <= rec$wf_rep_q75 + 1e-12)
}
# Verify paired_vs_ridge_wf_delta against same-cohort Nested Ridge row
ridge_map <- list()
for (rec in oof_raw) {
  if (rec$model_class == "Nested_Ridge") ridge_map[[rec$cohort_endpoint]] <- rec$wf_delta
}
n_paired_checked <- 0L
for (rec in oof_raw) {
  if (rec$metric_type == "C-index" && rec$model_class != "Nested_Ridge") {
    rd_d <- ridge_map[[rec$cohort_endpoint]]
    stopifnot(abs(rec$paired_vs_ridge_wf_delta - (rec$wf_delta - rd_d)) < 1e-12)
    n_paired_checked <- n_paired_checked + 1L
  }
}
stopifnot(n_paired_checked == 25L)
cat(sprintf("ALL UNROUNDED IDENTITIES PASSED: 35/35 wf_delta, 35/35 pool_delta, %d/25 paired Cox diffs!\n", n_paired_checked))

oof_df <- do.call(rbind, lapply(oof_raw, function(r) {
  data.frame(
    cohort_endpoint = r$cohort_endpoint, metric_type = r$metric_type,
    model_class = r$model_class, model_name = r$model_name,
    n = r$n, events = r$events, repeats_folds = r$repeats_folds,
    fixed_raw_base = round(r$fixed_raw_base, 4),
    wf_base = round(r$wf_base, 4), wf_new = round(r$wf_new, 4), wf_delta = round(r$wf_delta, 4),
    wf_rep_q25 = round(r$wf_rep_q25, 4), wf_rep_med = round(r$wf_rep_med, 4),
    wf_rep_q75 = round(r$wf_rep_q75, 4), wf_rep_IQR = round(r$wf_rep_IQR, 4),
    wf_pct_rep_pos = round(r$wf_pct_rep_pos, 1),
    pool_base = round(r$pool_base, 4), pool_new = round(r$pool_new, 4), pool_delta = round(r$pool_delta, 4),
    cond_boot_lo = round(r$cond_boot_lo, 4), cond_boot_hi = round(r$cond_boot_hi, 4),
    idgrp_boot_wf_lo = if (is.na(r$idgrp_boot_wf_lo)) NA_real_ else round(r$idgrp_boot_wf_lo, 4),
    idgrp_boot_wf_hi = if (is.na(r$idgrp_boot_wf_hi)) NA_real_ else round(r$idgrp_boot_wf_hi, 4),
    idgrp_boot_pool_lo = if (is.na(r$idgrp_boot_pool_lo)) NA_real_ else round(r$idgrp_boot_pool_lo, 4),
    idgrp_boot_pool_hi = if (is.na(r$idgrp_boot_pool_hi)) NA_real_ else round(r$idgrp_boot_pool_hi, 4),
    n_boot_valid = r$n_boot_valid,
    paired_vs_ridge_wf_delta = if (is.na(r$paired_vs_ridge_wf_delta)) NA_real_ else round(r$paired_vs_ridge_wf_delta, 4),
    stringsAsFactors = FALSE
  )
}))
cox_art_df <- do.call(rbind, cox_art_rows)
ridge_diag_df <- do.call(rbind, ridge_diag_rows)

write.csv(oof_df, file.path(out_dir, "18_unified_oof_single_vs_ridge.csv"), row.names = FALSE)
write.csv(cox_art_df, file.path(out_dir, "17_cox_within_fold_vs_pooled_oof.csv"), row.names = FALSE)
write.csv(ridge_diag_df, file.path(out_dir, "18b_ridge_fold_diagnostics.csv"), row.names = FALSE)
} # end if (!CAL_ONLY) for Section 5

# ==============================================================================
# 6. Strict In-Fold H0_train(t) Calibration & Shared-Evaluable 11-Threshold DCA
#    Using the EXACT SAME Unified Predictions from Steps 3 & 4 (M_new18 Fixed!)
# ==============================================================================
cat("\n--- Computing Strict In-Fold OOF Calibration & 11-Threshold DCA (Unified Predictions) ---\n")
thr_bp_all <- seq(50L, 450L, by = 25L)
thr_bp_11  <- seq(100L, 350L, by = 25L)
stopifnot(length(thr_bp_11) == 11L)

ipcw_weights_surv <- function(time, status, t_hor) {
  sf_c <- survfit(Surv(time, 1 - status) ~ 1)
  get_G <- function(tt) {
    idx <- findInterval(tt, sf_c$time)
    ifelse(idx == 0, 1, sf_c$surv[idx])
  }
  y_bin <- as.integer(time <= t_hor & status == 1)
  G_ev <- pmax(get_G(pmin(time, t_hor)), 0.05)
  w <- ifelse(time <= t_hor & status == 1, 1 / G_ev,
              ifelse(time > t_hor, 1 / pmax(get_G(t_hor), 0.05), 0))
  list(y = y_bin, w = w, n_at_risk = sum(time >= t_hor), n_ev_by_t = sum(y_bin == 1))
}

eval_surv_cal_dca <- function(label, df, tcol, ecol, lp0, lp1, r0, r1, t_hor) {
  tm <- df[[tcol]]; ev <- df[[ecol]]
  # Exact KM observed risk at t_hor (Vickers et al. 2008 survival DCA standard)
  sf_all <- survfit(Surv(tm, ev) ~ 1)
  ia <- which(sf_all$time <= t_hor)
  obs_risk <- if (length(ia) == 0) 0 else (1 - sf_all$surv[max(ia)])
  iw <- ipcw_weights_surv(tm, ev, t_hor)
  ok <- iw$w > 0
  # Graf IPCW Brier score (mean over full cohort)
  brier0 <- mean(iw$w * (iw$y - r0)^2)
  brier1 <- mean(iw$w * (iw$y - r1)^2)

  # Full-follow-up Cox OOF calibration slope
  cf0 <- coxph(Surv(tm, ev) ~ lp0); cf1 <- coxph(Surv(tm, ev) ~ lp1)
  s0_full <- as.numeric(coef(cf0)[1]); se0_full <- sqrt(as.numeric(vcov(cf0)[1, 1]))
  s1_full <- as.numeric(coef(cf1)[1]); se1_full <- sqrt(as.numeric(vcov(cf1)[1, 1]))

  # Fixed-horizon IPCW cloglog calibration slope
  cl0 <- log(-log(1 - pmin(pmax(r0[ok], 1e-4), 1 - 1e-4)))
  cl1 <- log(-log(1 - pmin(pmax(r1[ok], 1e-4), 1 - 1e-4)))
  g0 <- suppressWarnings(glm(iw$y[ok] ~ cl0, family = binomial(link = "cloglog"), weights = iw$w[ok]))
  g1 <- suppressWarnings(glm(iw$y[ok] ~ cl1, family = binomial(link = "cloglog"), weights = iw$w[ok]))
  s0_hor <- as.numeric(coef(g0)[2]); se0_hor <- summary(g0)$coefficients[2, 2]
  s1_hor <- as.numeric(coef(g1)[2]); se1_hor <- summary(g1)$coefficients[2, 2]

  # Vickers et al. (2008) KM survival Net Benefit at each threshold
  nb_km_arm <- function(mask, pt) {
    if (sum(mask) < 5L) return(NA_real_)
    sf_m <- survfit(Surv(tm[mask], ev[mask]) ~ 1)
    ii <- which(sf_m$time <= t_hor)
    r_m <- if (length(ii) == 0) 0 else (1 - sf_m$surv[max(ii)])
    frac <- mean(mask)
    r_m * frac - (1 - r_m) * frac * (pt / (1 - pt))
  }

  dca_rows <- lapply(thr_bp_all, function(bp) {
    pt <- bp / 1000
    hi0 <- r0 >= pt; hi1 <- r1 >= pt
    n_hr0 <- sum(hi0); n_hr1 <- sum(hi1)
    both_ok <- (n_hr0 >= 5L && n_hr1 >= 5L)
    nb_all <- obs_risk - (1 - obs_risk) * (pt / (1 - pt))
    nb0 <- if (both_ok) nb_km_arm(hi0, pt) else NA_real_
    nb1 <- if (both_ok) nb_km_arm(hi1, pt) else NA_real_
    data.frame(
      cohort_model = label, horizon = paste0(t_hor, "y"), horizon_years = as.numeric(t_hor),
      thr_bp = bp, threshold = pt,
      n_high_base = n_hr0, n_high_new = n_hr1, both_evaluable = both_ok,
      NB_all = round(nb_all, 5), NB_base = round(nb0, 5), NB_new = round(nb1, 5),
      delta_NB = if (both_ok) round(nb1 - nb0, 5) else NA_real_,
      stringsAsFactors = FALSE
    )
  })
  dca_df <- do.call(rbind, dca_rows)
  d11 <- dca_df[dca_df$thr_bp %in% thr_bp_11, ]
  stopifnot(nrow(d11) == 11L)
  d11_sh <- d11[d11$both_evaluable, ]

  sum_row <- data.frame(
    cohort_model = label, horizon = paste0(t_hor, "y"), horizon_years = as.numeric(t_hor),
    n = nrow(df), n_at_risk_horizon = iw$n_at_risk, n_events_by_horizon = iw$n_ev_by_t,
    obs_event_risk = round(obs_risk, 4),
    mean_pred_base = round(mean(r0), 4), mean_pred_new = round(mean(r1), 4),
    CITL_base = round(mean(r0) - obs_risk, 4), CITL_new = round(mean(r1) - obs_risk, 4),
    full_cox_slope_base = round(s0_full, 3), full_cox_slope_base_lo = round(s0_full - 1.96 * se0_full, 3), full_cox_slope_base_hi = round(s0_full + 1.96 * se0_full, 3),
    full_cox_slope_new  = round(s1_full, 3), full_cox_slope_new_lo  = round(s1_full - 1.96 * se1_full, 3), full_cox_slope_new_hi  = round(s1_full + 1.96 * se1_full, 3),
    horizon_cal_slope_base = round(s0_hor, 3), horizon_cal_slope_base_lo = round(s0_hor - 1.96 * se0_hor, 3), horizon_cal_slope_base_hi = round(s0_hor + 1.96 * se0_hor, 3),
    horizon_cal_slope_new  = round(s1_hor, 3), horizon_cal_slope_new_lo  = round(s1_hor - 1.96 * se1_hor, 3), horizon_cal_slope_new_hi  = round(s1_hor + 1.96 * se1_hor, 3),
    Brier_base = round(brier0, 4), Brier_new = round(brier1, 4), delta_Brier = round(brier1 - brier0, 4),
    n_thr_10_35_total = 11L, n_thr_10_35_shared_eval = nrow(d11_sh),
    mean_delta_NB = if (nrow(d11_sh) > 0) round(mean(d11_sh$delta_NB), 4) else NA_real_,
    pct_shared_thr_improved = if (nrow(d11_sh) > 0) round(100 * mean(d11_sh$delta_NB > 0), 1) else NA_real_,
    min_delta_NB = if (nrow(d11_sh) > 0) round(min(d11_sh$delta_NB), 4) else NA_real_,
    max_delta_NB = if (nrow(d11_sh) > 0) round(max(d11_sh$delta_NB), 4) else NA_real_,
    stringsAsFactors = FALSE
  )
  list(summary = sum_row, dca = dca_df)
}

eval_binary_cal_dca <- function(label, y, p0, p1) {
  obs_risk <- mean(y)
  brier0 <- mean((y - p0)^2); brier1 <- mean((y - p1)^2)
  lg0 <- qlogis(pmin(pmax(p0, 1e-6), 1 - 1e-6))
  lg1 <- qlogis(pmin(pmax(p1, 1e-6), 1 - 1e-6))
  g0 <- glm(y ~ lg0, family = binomial()); g1 <- glm(y ~ lg1, family = binomial())
  s0 <- as.numeric(coef(g0)[2]); se0 <- summary(g0)$coefficients[2, 2]
  s1 <- as.numeric(coef(g1)[2]); se1 <- summary(g1)$coefficients[2, 2]

  dca_rows <- lapply(thr_bp_all, function(bp) {
    pt <- bp / 1000
    n_hr0 <- sum(p0 >= pt); n_hr1 <- sum(p1 >= pt)
    both_ok <- (n_hr0 >= 5L && n_hr1 >= 5L)
    nb_all <- obs_risk - (1 - obs_risk) * (pt / (1 - pt))
    nb0 <- if (n_hr0 >= 5L) mean(p0 >= pt & y == 1) - mean(p0 >= pt & y == 0) * (pt / (1 - pt)) else NA_real_
    nb1 <- if (n_hr1 >= 5L) mean(p1 >= pt & y == 1) - mean(p1 >= pt & y == 0) * (pt / (1 - pt)) else NA_real_
    data.frame(
      cohort_model = label, horizon = "Binary_MDSp", horizon_years = NA_real_,
      thr_bp = bp, threshold = pt,
      n_high_base = n_hr0, n_high_new = n_hr1, both_evaluable = both_ok,
      NB_all = round(nb_all, 5), NB_base = round(nb0, 5), NB_new = round(nb1, 5),
      delta_NB = if (both_ok) round(nb1 - nb0, 5) else NA_real_,
      stringsAsFactors = FALSE
    )
  })
  dca_df <- do.call(rbind, dca_rows)
  d11 <- dca_df[dca_df$thr_bp %in% thr_bp_11, ]
  stopifnot(nrow(d11) == 11L)
  d11_sh <- d11[d11$both_evaluable, ]

  sum_row <- data.frame(
    cohort_model = label, horizon = "Binary_MDSp", horizon_years = NA_real_,
    n = length(y), n_at_risk_horizon = length(y), n_events_by_horizon = sum(y == 1),
    obs_event_risk = round(obs_risk, 4),
    mean_pred_base = round(mean(p0), 4), mean_pred_new = round(mean(p1), 4),
    CITL_base = round(mean(p0) - obs_risk, 4), CITL_new = round(mean(p1) - obs_risk, 4),
    full_cox_slope_base = round(s0, 3), full_cox_slope_base_lo = round(s0 - 1.96 * se0, 3), full_cox_slope_base_hi = round(s0 + 1.96 * se0, 3),
    full_cox_slope_new  = round(s1, 3), full_cox_slope_new_lo  = round(s1 - 1.96 * se1, 3), full_cox_slope_new_hi  = round(s1 + 1.96 * se1, 3),
    horizon_cal_slope_base = round(s0, 3), horizon_cal_slope_base_lo = round(s0 - 1.96 * se0, 3), horizon_cal_slope_base_hi = round(s0 + 1.96 * se0, 3),
    horizon_cal_slope_new  = round(s1, 3), horizon_cal_slope_new_lo  = round(s1 - 1.96 * se1, 3), horizon_cal_slope_new_hi  = round(s1 + 1.96 * se1, 3),
    Brier_base = round(brier0, 4), Brier_new = round(brier1, 4), delta_Brier = round(brier1 - brier0, 4),
    n_thr_10_35_total = 11L, n_thr_10_35_shared_eval = nrow(d11_sh),
    mean_delta_NB = if (nrow(d11_sh) > 0) round(mean(d11_sh$delta_NB), 4) else NA_real_,
    pct_shared_thr_improved = if (nrow(d11_sh) > 0) round(100 * mean(d11_sh$delta_NB > 0), 1) else NA_real_,
    min_delta_NB = if (nrow(d11_sh) > 0) round(min(d11_sh$delta_NB), 4) else NA_real_,
    max_delta_NB = if (nrow(d11_sh) > 0) round(max(d11_sh$delta_NB), 4) else NA_real_,
    stringsAsFactors = FALSE
  )
  list(summary = sum_row, dca = dca_df)
}

cal_specs <- list(
  list(key = "Shiozawa_PureNonOv_LFS__DOM_Mature_Myeloid", lbl_pfx = "Shiozawa Pure LFS: IPSS-M + Mature_Myeloid"),
  list(key = "Shiozawa_PureNonOv_OS__TE_LTR_log2",         lbl_pfx = "Shiozawa Pure OS: IPSS-M + TE_LTR"),
  list(key = "Gerstung_PureNonOv_LFS__SIG_EMK_Erythroid_Mega", lbl_pfx = "Gerstung Pure LFS: IPSS-M + EMK")
)

cal_sum_list <- list(); dca_all_list <- list()
for (cs in cal_specs) {
  ci <- cal_inputs[[cs$key]]
  for (t_hor in c(2, 3)) {
    lbl <- sprintf("%s (%dy)", cs$lbl_pfx, t_hor)
    rr <- ci$risk_avg[[as.character(t_hor)]]
    res_c <- eval_surv_cal_dca(lbl, ci$df, ci$tc, ci$ec, ci$lp0_avg, ci$lp1_avg, rr$r0, rr$r1, t_hor)
    cal_sum_list[[length(cal_sum_list) + 1]] <- res_c$summary
    dca_all_list[[length(dca_all_list) + 1]] <- res_c$dca
  }
}
res_tr_c <- eval_binary_cal_dca("TRIAGE Pure MDS (166): Fair Base + IMP_Stem (Binary)", y_tr, p0_tr_avg, tr_p1_imp)
cal_sum_list[[length(cal_sum_list) + 1]] <- res_tr_c$summary
dca_all_list[[length(dca_all_list) + 1]] <- res_tr_c$dca

cal_df <- do.call(rbind, cal_sum_list)
dca_df <- do.call(rbind, dca_all_list)
write.csv(cal_df, file.path(out_dir, "20_oof_calibration_and_11thr_dca.csv"), row.names = FALSE)
write.csv(dca_df, file.path(out_dir, "20b_dca_curves_v2.csv"), row.names = FALSE)

# ==============================================================================
# 7. M_new12: Unrounded Fine-Gray Wald p-values & Exact 12-Test BH-FDR
# ==============================================================================
cat("\n--- Recomputing Shiozawa Fine-Gray Competing Risks with Unrounded Wald p-values ---\n")
cr_status <- ifelse(sh_lfs$AML_STATUS == 1, 1L, ifelse(sh_lfs$LFS_STATUS == 1, 2L, 0L))
stopifnot(sum(cr_status == 1L) == 7L, sum(cr_status == 2L) == 6L)

cr_feats <- c("DOM_Mature_Myeloid", "DOM_Stem_Progenitor", "DOM_Tcell_Effector_TIS",
              "TE_LTR_log2", "TE_LINE_log2", "DOM_Aging_Inflam_PC1")

cr_raw_list <- lapply(cr_feats, function(ft) {
  xv <- as.numeric(scale(sh_lfs[[ft]]))
  covm <- cbind(IPSSM = sh_lfs$IPSSMscore_mean, feat = xv)
  f_aml <- crr(sh_lfs$LFS_YEARS, cr_status, cov1 = covm, failcode = 1, cencode = 0)
  f_dth <- crr(sh_lfs$LFS_YEARS, cr_status, cov1 = covm, failcode = 2, cencode = 0)

  b1 <- as.numeric(f_aml$coef[2]); se1 <- sqrt(as.numeric(f_aml$var[2, 2]))
  p1 <- 2 * pnorm(-abs(b1 / se1))

  b2 <- as.numeric(f_dth$coef[2]); se2 <- sqrt(as.numeric(f_dth$var[2, 2]))
  p2 <- 2 * pnorm(-abs(b2 / se2))

  # Also check cause-specific Cox (unrounded Wald)
  cs1 <- coxph(Surv(sh_lfs$LFS_YEARS, cr_status == 1L) ~ sh_lfs$IPSSMscore_mean + xv)
  cs2 <- coxph(Surv(sh_lfs$LFS_YEARS, cr_status == 2L) ~ sh_lfs$IPSSMscore_mean + xv)
  cs1_b <- as.numeric(coef(cs1)[2]); cs1_se <- sqrt(as.numeric(vcov(cs1)[2, 2]))
  cs2_b <- as.numeric(coef(cs2)[2]); cs2_se <- sqrt(as.numeric(vcov(cs2)[2, 2]))

  list(
    feature = ft, n = nrow(sh_lfs), n_aml = 7L, n_pre_aml_death = 6L,
    FG_AML_sHR = exp(b1), FG_AML_lo = exp(b1 - 1.96 * se1), FG_AML_hi = exp(b1 + 1.96 * se1), FG_AML_p = p1,
    FG_NonAMLDeath_sHR = exp(b2), FG_NonAMLDeath_lo = exp(b2 - 1.96 * se2), FG_NonAMLDeath_hi = exp(b2 + 1.96 * se2), FG_NonAMLDeath_p = p2,
    CS_AML_HR = exp(cs1_b), CS_AML_p = 2 * pnorm(-abs(cs1_b / cs1_se)),
    CS_NonAMLDeath_HR = exp(cs2_b), CS_NonAMLDeath_p = 2 * pnorm(-abs(cs2_b / cs2_se))
  )
})

p_all_12 <- c(sapply(cr_raw_list, `[[`, "FG_AML_p"), sapply(cr_raw_list, `[[`, "FG_NonAMLDeath_p"))
q_all_12 <- p.adjust(p_all_12, method = "BH")
cr_df <- do.call(rbind, lapply(seq_along(cr_raw_list), function(i) {
  r <- cr_raw_list[[i]]
  data.frame(
    feature = r$feature, n = r$n, n_aml = r$n_aml, n_pre_aml_death = r$n_pre_aml_death,
    FG_AML_sHR = round(r$FG_AML_sHR, 4), FG_AML_lo = round(r$FG_AML_lo, 4), FG_AML_hi = round(r$FG_AML_hi, 4),
    FG_AML_p = signif(r$FG_AML_p, 6), FG_AML_BH_q_12tests = round(q_all_12[i], 4),
    FG_NonAMLDeath_sHR = round(r$FG_NonAMLDeath_sHR, 4), FG_NonAMLDeath_lo = round(r$FG_NonAMLDeath_lo, 4),
    FG_NonAMLDeath_hi = round(r$FG_NonAMLDeath_hi, 4), FG_NonAMLDeath_p = signif(r$FG_NonAMLDeath_p, 6),
    FG_NonAMLDeath_BH_q_12tests = round(q_all_12[i + length(cr_raw_list)], 4),
    CS_AML_HR = round(r$CS_AML_HR, 4), CS_AML_p = signif(r$CS_AML_p, 6),
    CS_NonAMLDeath_HR = round(r$CS_NonAMLDeath_HR, 4), CS_NonAMLDeath_p = signif(r$CS_NonAMLDeath_p, 6),
    stringsAsFactors = FALSE
  )
}))
write.csv(cr_df, file.path(out_dir, "12_shiozawa_competing_risks.csv"), row.names = FALSE)

cat("\n=== SUMMARY OF R4A UNIFIED RECALCULATION ===\n")
if (!CAL_ONLY) {
cat("\n1. Nested Ridge rows (zero identity error):\n")
print(oof_df[oof_df$model_class == "Nested_Ridge", c("cohort_endpoint", "wf_base", "wf_new", "wf_delta", "wf_rep_q25", "wf_rep_med", "wf_rep_q75", "wf_pct_rep_pos", "pool_delta")])
cat("\n2. Core single-axis bootstrap rows (TRUE n_boot_valid):\n")
print(oof_df[!is.na(oof_df$n_boot_valid), c("cohort_endpoint", "model_name", "wf_delta", "wf_rep_q25", "wf_rep_q75", "idgrp_boot_wf_lo", "idgrp_boot_wf_hi", "n_boot_valid")])
}
cat("\n3. Strict In-Fold Calibration & 11-Thr DCA (3y & Binary):\n")
print(cal_df[cal_df$horizon %in% c("3y", "Binary_MDSp"), c("cohort_model", "mean_pred_new", "full_cox_slope_base", "full_cox_slope_new", "delta_Brier", "mean_delta_NB", "pct_shared_thr_improved")])
cat("\n4. Unrounded Fine-Gray 12-Test BH-FDR:\n")
print(cr_df[, c("feature", "FG_AML_sHR", "FG_AML_p", "FG_AML_BH_q_12tests", "FG_NonAMLDeath_sHR", "FG_NonAMLDeath_p", "FG_NonAMLDeath_BH_q_12tests")])
cat("\n=== 27e_v2_r4_unified_oof_and_fg.R COMPLETED CLEANLY ===\n")
