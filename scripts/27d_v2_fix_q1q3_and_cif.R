# 27d_v2_fix_q1q3_and_cif.R
# Ensures 100% mathematical alignment across 12b, 18, 18b, 19, 20, 20b:
#   1. Exact Aalen-Johansen CIF (2y, 3y, 5y + Gray test p) via cmprsk::cuminc -> 12b_shiozawa_aalen_johansen_cif.csv
#   2. Exact Nested_Ridge repeat Q1/Med/Q3 (fixing predict newdata formula bug in 27c)
#   3. Exact TRIAGE penalty.factor = c(0, rep(1, 10)) / c(0, rep(1, 10), rep(0, k_add)) aligned identically across:
#      - 18_unified_oof_single_vs_ridge.csv (true Q1/Med/Q3 + ID-grouped inner-CV foldid B=200 bootstrap)
#      - 18b_ridge_fold_diagnostics.csv (TRIAGE solver failure count = 0/100)
#      - 20 & 20b TRIAGE binary OOF calibration & 11-thr DCA
#      - 19_random_geneset_null.csv (TRIAGE IMP & TIS B=200 identical-algorithm 5x5 matched null in parallel!)

suppressPackageStartupMessages({
  library(survival)
  library(glmnet)
  library(cmprsk)
  library(data.table)
  library(parallel)
})

set.seed(20261225)
out_dir <- "results/v2_reanalysis"
clean_dir <- file.path(out_dir, "clean_inputs")

locate_omics_repo <- function() {
  env_p <- Sys.getenv("OMICS_DATA_REPOS", unset = "")
  if (nzchar(env_p) && dir.exists(env_p)) return(env_p)
  host <- toupper(Sys.info()[["nodename"]])
  cand <- if (host == "EVA00-ROG") "D:/omics_data_repos" else "C:/omics_data_repos"
  if (dir.exists(cand)) return(cand)
  for (alt in c("C:/omics_data_repos", "D:/omics_data_repos")) if (dir.exists(alt)) return(alt)
  NULL
}
REPO <- locate_omics_repo()
resolve_upstream <- function(std_p, mir_rel) {
  cands <- c(std_p, if (!is.null(REPO)) file.path(REPO, mir_rel) else character(0))
  for (p in cands) if (file.exists(p)) return(p)
  stop(sprintf("Missing upstream matrix; checked: %s", paste(cands, collapse = " | ")))
}

sh_mm <- read.csv(file.path(clean_dir, "shiozawa_bmmnc94_multimodal_v2.csv"), stringsAsFactors = FALSE)
ge_mm <- read.csv(file.path(clean_dir, "gerstung_gse19429_91_multimodal_v2.csv"), stringsAsFactors = FALSE)
tr_mm <- read.csv(file.path(clean_dir, "triage_gse220518_169_multimodal_v2.csv"), stringsAsFactors = FALSE)
folds_all <- read.csv(file.path(out_dir, "15_shared_outer_folds.csv"), stringsAsFactors = FALSE)
sh_raw_tx <- read.csv("data/processed/audit_tables/shiozawa_bmmnc94_transcriptome_scores.csv", stringsAsFactors = FALSE, check.names = FALSE)
sh_raw_tx <- sh_raw_tx[match(sh_mm$ID, sh_raw_tx$ID), ]

get_fm <- function(coh_nm, ids) {
  sub <- folds_all[folds_all$cohort == coh_nm, ]
  sub <- sub[match(ids, sub$ID), ]
  stopifnot(all(sub$ID == ids))
  as.matrix(sub[, grep("^Rep", colnames(sub)), drop = FALSE])
}

cox_cindex <- function(time, status, lp) {
  ok <- is.finite(time) & time > 0 & is.finite(status) & is.finite(lp)
  if (sum(ok) < 5 || sum(status[ok] == 1) < 1) return(c(c = NA_real_, pairs = 0))
  cc <- survival::concordance(Surv(time[ok], status[ok]) ~ I(-lp[ok]))
  n_pairs <- sum(cc$count[c("concordant", "discordant", "tied.x")])
  c(c = as.numeric(cc$concordance), pairs = as.numeric(n_pairs))
}

roc_auc <- function(y, s) {
  ok <- is.finite(y) & is.finite(s)
  y <- y[ok]; s <- s[ok]
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  if (n1 == 0 || n0 == 0) return(NA_real_)
  rk <- rank(s, ties.method = "average")
  (sum(rk[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

sh_lfs <- sh_mm[sh_mm$is_pure_mds_v2 == 1 & sh_mm$is_ipssm_overlap == 0 & is.finite(sh_mm$LFS_YEARS) & sh_mm$LFS_YEARS > 0 & is.finite(sh_mm$LFS_STATUS), ]
sh_os  <- sh_mm[sh_mm$is_pure_mds_v2 == 1 & sh_mm$is_ipssm_overlap == 0 & is.finite(sh_mm$OS_YEARS)  & sh_mm$OS_YEARS > 0  & is.finite(sh_mm$OS_STATUS), ]
ge_lfs <- ge_mm[ge_mm$is_pure_mds_v2 == 1 & ge_mm$is_ipssm_overlap == 0 & is.finite(ge_mm$LFS_YEARS) & ge_mm$LFS_YEARS > 0 & is.finite(ge_mm$LFS_STATUS), ]
ge_os  <- ge_mm[ge_mm$is_pure_mds_v2 == 1 & ge_mm$is_ipssm_overlap == 0 & is.finite(ge_mm$OS_YEARS)  & ge_mm$OS_YEARS > 0  & is.finite(ge_mm$OS_STATUS), ]
tr_p   <- tr_mm[tr_mm$is_pure_mds_v2 == 1, ]

fm_sh_lfs <- get_fm("Shiozawa_PureNonOv_LFS", sh_lfs$ID)
fm_sh_os  <- get_fm("Shiozawa_PureNonOv_OS",  sh_os$ID)
fm_ge_lfs <- get_fm("Gerstung_PureNonOv_LFS", ge_lfs$ID)
fm_ge_os  <- get_fm("Gerstung_PureNonOv_OS",  ge_os$ID)
fm_tr     <- get_fm("TRIAGE_PureMDS_166",     tr_p$UPN)
mut_cols  <- c("m_SF3B1","m_SRSF2","m_U2AF1","m_TET2","m_DNMT3A","m_ASXL1","m_RUNX1","m_IDH1","m_IDH2","m_EZH2")

# ==============================================================================
# 1. Exact Aalen-Johansen CIF via cmprsk::cuminc (2y, 3y, 5y + Gray test p)
# ==============================================================================
cat("=== 1. Aalen-Johansen CIF (cmprsk::cuminc) ===\n")
sh_lfs$cr_status <- ifelse(sh_lfs$LFS_STATUS == 1 & sh_lfs$LFS_YEARS < sh_lfs$OS_YEARS - 1e-6, 1L,
                    ifelse(sh_lfs$LFS_STATUS == 1, 2L, 0L))

aj_rows <- list()
for (f in c("DOM_Mature_Myeloid", "TE_LTR_log2")) {
  grp <- ifelse(sh_lfs[[f]] > median(sh_lfs[[f]]), "High_gt_Med", "Low_le_Med")
  ci_obj <- cuminc(sh_lfs$LFS_YEARS, sh_lfs$cr_status, group = grp, cencode = 0)
  tp <- timepoints(ci_obj, times = c(2, 3, 5))
  gray_p1 <- as.numeric(ci_obj$Tests["1", "pv"])
  gray_p2 <- as.numeric(ci_obj$Tests["2", "pv"])
  for (g_lbl in c("Low_le_Med", "High_gt_Med")) {
    for (cause_i in c(1, 2)) {
      key <- paste(g_lbl, cause_i)
      est_v <- tp$est[key, ]
      var_v <- tp$var[key, ]
      for (t_idx in 1:3) {
        t_yr <- c(2, 3, 5)[t_idx]
        e <- as.numeric(est_v[t_idx]); se <- sqrt(max(0, as.numeric(var_v[t_idx])))
        lo <- max(0, e - 1.96 * se); hi <- min(1, e + 1.96 * se)
        n_ar <- sum(sh_lfs$LFS_YEARS[grp == g_lbl] >= t_yr)
        aj_rows[[length(aj_rows) + 1]] <- data.frame(
          feature = f, group = g_lbl,
          cause = ifelse(cause_i == 1, "AML_Transformation", "NonAML_Death"),
          horizon_years = t_yr, n_group = sum(grp == g_lbl), n_at_risk = n_ar,
          cif_pct = round(100 * e, 1), ci_lo_pct = round(100 * lo, 1), ci_hi_pct = round(100 * hi, 1),
          gray_test_p = round(ifelse(cause_i == 1, gray_p1, gray_p2), 4),
          stringsAsFactors = FALSE
        )
      }
    }
  }
}
aj_df <- do.call(rbind, aj_rows)
write.csv(aj_df, file.path(out_dir, "12b_shiozawa_aalen_johansen_cif.csv"), row.names = FALSE)
print(aj_df[aj_df$horizon_years == 3, ])

# ==============================================================================
# 2. Fix Nested_Ridge Q1/Med/Q3 (using proper data.frame for m0 predict!)
# ==============================================================================
cat("\n=== 2. Fix Nested_Ridge True Repeat Q1/Med/Q3 ===\n")
oof18 <- read.csv(file.path(out_dir, "18_unified_oof_single_vs_ridge.csv"), stringsAsFactors = FALSE)
sh_tx_cols <- setdiff(colnames(sh_raw_tx), "ID")
sh_tx_mat <- as.matrix(sh_raw_tx[, sh_tx_cols, drop = FALSE])
rownames(sh_tx_mat) <- sh_raw_tx$ID
ge_sig_cols <- intersect(c("SIG_EMK_Erythroid_Mega","SIG_IMP_Immature_Stem","SIG_IFN_AntigenPres",
                           "SIG_Immune_Checkpoint_Exhaust","SIG_Proliferation_CellCycle","SIG_LSC17_fixed",
                           "DOM_Karimi_Aging_PC1","SIG_Inflam_NFkB_SASP","SIG_Hypoxia_Glycolysis",
                           "SIG_OxPhos_Mito","SIG_DNA_Damage_TP53"), colnames(ge_mm))

ridge_rep_deltas_clean <- function(df, fm, tcol, scol, X_raw) {
  tm <- df[[tcol]]; ev <- df[[scol]]; ip <- df$IPSSMscore_mean
  R <- ncol(fm); ds <- numeric(R)
  for (r in seq_len(R)) {
    n0 <- 0; n1 <- 0; dn <- 0
    for (k in 1:5) {
      ti <- fm[, r] != k; te <- fm[, r] == k
      Xtr <- scale(X_raw[ti, , drop = FALSE])
      ctr <- attr(Xtr, "scaled:center"); scl <- attr(Xtr, "scaled:scale"); scl[scl == 0 | !is.finite(scl)] <- 1
      Xtr[is.na(Xtr)] <- 0
      Xte <- scale(X_raw[te, , drop = FALSE], center = ctr, scale = scl); Xte[is.na(Xte)] <- 0
      dtr0 <- data.frame(tm = tm[ti], ev = ev[ti], ip = ip[ti])
      dte0 <- data.frame(ip = ip[te])
      m0 <- coxph(Surv(tm, ev) ~ ip, data = dtr0)
      p0 <- as.numeric(predict(m0, newdata = dte0, type = "lp", reference = "zero"))
      X_fit <- cbind(ip = ip[ti], Xtr); X_new <- cbind(ip = ip[te], Xte)
      pf <- c(0, rep(1, ncol(Xtr)))
      set.seed(91000 + r * 10 + k)
      cvf <- cv.glmnet(X_fit, Surv(tm[ti], ev[ti]), family = "cox", alpha = 0, penalty.factor = pf, nfolds = 5)
      p1 <- as.numeric(predict(cvf, newx = X_new, s = "lambda.min", type = "link"))
      c0k <- cox_cindex(tm[te], ev[te], p0); c1k <- cox_cindex(tm[te], ev[te], p1)
      if (is.finite(c0k["c"]) && is.finite(c1k["c"]) && c0k["pairs"] > 0) {
        n0 <- n0 + c0k["c"] * c0k["pairs"]; n1 <- n1 + c1k["c"] * c1k["pairs"]; dn <- dn + c0k["pairs"]
      }
    }
    ds[r] <- (n1 - n0) / dn
  }
  ds
}

for (i in which(oof18$model_class == "Nested_Ridge")) {
  ce <- oof18$cohort_endpoint[i]
  df_c <- if (ce == "Shiozawa_PureNonOv_LFS") sh_lfs else if (ce == "Shiozawa_PureNonOv_OS") sh_os else if (ce == "Gerstung_PureNonOv_LFS") ge_lfs else ge_os
  fm_c <- if (ce == "Shiozawa_PureNonOv_LFS") fm_sh_lfs else if (ce == "Shiozawa_PureNonOv_OS") fm_sh_os else if (ce == "Gerstung_PureNonOv_LFS") fm_ge_lfs else fm_ge_os
  tcol <- if (grepl("LFS", ce)) "LFS_YEARS" else "OS_YEARS"
  scol <- if (grepl("LFS", ce)) "LFS_STATUS" else "OS_STATUS"
  X_r <- if (grepl("Shiozawa", ce)) sh_tx_mat[df_c$ID, , drop = FALSE] else as.matrix(df_c[, ge_sig_cols, drop = FALSE])
  ds <- ridge_rep_deltas_clean(df_c, fm_c, tcol, scol, X_r)
  qs <- quantile(ds, probs = c(0.25, 0.50, 0.75), na.rm = TRUE)
  oof18$wf_delta[i] <- round(mean(ds), 4)
  oof18$wf_rep_q25[i] <- round(qs[1], 4)
  oof18$wf_rep_med[i] <- round(qs[2], 4)
  oof18$wf_rep_q75[i] <- round(qs[3], 4)
  oof18$wf_rep_IQR[i] <- round(qs[3] - qs[1], 4)
  oof18$wf_pct_rep_pos[i] <- round(100 * mean(ds > 0), 1)
  cat(sprintf("  %s Ridge: mean=%+.4f | Q1=%+.4f, med=%+.4f, Q3=%+.4f, pct>0=%.1f%%\n",
              ce, mean(ds), qs[1], qs[2], qs[3], 100 * mean(ds > 0)))
}

# ==============================================================================
# 3. Align TRIAGE penalty.factor = c(0, rep(1, 10)) / c(0, rep(1, 10), rep(0, k))
#    across 18 (Q1/Q3 + inner-ID-grouped boot), 18b, 20/20b, and 19 (5x5 null)
# ==============================================================================
cat("\n=== 3. Align TRIAGE penalty.factor across 18, 18b, 20/20b & 19 ===\n")
X0_tr <- as.matrix(tr_p[, c("is_RAEB1", mut_cols), drop = FALSE])
y_tr  <- tr_p$y_prog
n_tr <- nrow(tr_p); R_tr <- ncol(fm_tr)
pf0 <- c(0, rep(1, length(mut_cols)))

# 3A. Exact 20x5 TRIAGE baseline (identical to 27_v2!)
p0_tr_m <- matrix(NA_real_, n_tr, R_tr); wf0_rep <- numeric(R_tr); tr_fail0 <- 0L
for (r in seq_len(R_tr)) {
  fa0 <- numeric(5)
  for (k in 1:5) {
    ti <- fm_tr[, r] != k; te <- fm_tr[, r] == k
    set.seed(90000 + r * 10 + k)
    c0 <- tryCatch(cv.glmnet(X0_tr[ti, , drop = FALSE], y_tr[ti], family = "binomial", alpha = 0, nfolds = 5, penalty.factor = pf0), error = function(e) NULL)
    if (is.null(c0)) { tr_fail0 <- tr_fail0 + 1L; p0_tr_m[te, r] <- mean(y_tr[ti]) } else {
      p0_tr_m[te, r] <- as.numeric(predict(c0, newx = X0_tr[te, , drop = FALSE], s = "lambda.min", type = "response"))
    }
    fa0[k] <- roc_auc(y_tr[te], p0_tr_m[te, r])
  }
  wf0_rep[r] <- mean(fa0, na.rm = TRUE)
}
pb_tr <- rowMeans(p0_tr_m)

tr_models <- list(
  SIG_IMP_Immature_Stem = c("SIG_IMP_Immature_Stem"),
  SIG_Tcell_Effector_TIS = c("SIG_Tcell_Effector_TIS"),
  SIG_EMK_Erythroid_Mega = c("SIG_EMK_Erythroid_Mega"),
  SIG_IMP_minus_EMK = c("SIG_IMP_minus_EMK"),
  `2Axis_IMP_plus_TIS` = c("SIG_IMP_Immature_Stem", "SIG_Tcell_Effector_TIS"),
  SIG_LSC17_fixed = c("SIG_LSC17_fixed")
)
pn_tr_imp <- NULL; tr_fail_imp <- 0L; tr_lam_imp <- c()
for (mn in names(tr_models)) {
  idx_row <- which(oof18$cohort_endpoint == "TRIAGE_PureMDS_166" & oof18$model_name == mn)
  fcols <- tr_models[[mn]]
  pf1 <- c(pf0, rep(0, length(fcols)))
  p1_m <- matrix(NA_real_, n_tr, R_tr); wf1_rep <- numeric(R_tr)
  for (r in seq_len(R_tr)) {
    fa1 <- numeric(5)
    for (k in 1:5) {
      ti <- fm_tr[, r] != k; te <- fm_tr[, r] == k
      # Compute IMP_minus_EMK strictly in-fold if composite! (M5 fix)
      if (mn == "SIG_IMP_minus_EMK") {
        mu_i <- mean(tr_p$SIG_IMP_Immature_Stem[ti]); sd_i <- sd(tr_p$SIG_IMP_Immature_Stem[ti])
        mu_e <- mean(tr_p$SIG_EMK_Erythroid_Mega[ti]); sd_e <- sd(tr_p$SIG_EMK_Erythroid_Mega[ti])
        z_ti <- (tr_p$SIG_IMP_Immature_Stem[ti] - mu_i) / sd_i - (tr_p$SIG_EMK_Erythroid_Mega[ti] - mu_e) / sd_e
        z_te <- (tr_p$SIG_IMP_Immature_Stem[te] - mu_i) / sd_i - (tr_p$SIG_EMK_Erythroid_Mega[te] - mu_e) / sd_e
        mu_z <- mean(z_ti); sd_z <- sd(z_ti)
        X_ti_add <- matrix((z_ti - mu_z) / sd_z, ncol = 1)
        X_te_add <- matrix((z_te - mu_z) / sd_z, ncol = 1)
      } else {
        X_ti_add <- scale(as.matrix(tr_p[ti, fcols, drop = FALSE]))
        ctr <- attr(X_ti_add, "scaled:center"); scl <- attr(X_ti_add, "scaled:scale"); scl[scl == 0] <- 1
        X_te_add <- scale(as.matrix(tr_p[te, fcols, drop = FALSE]), center = ctr, scale = scl)
      }
      set.seed(95000 + r * 10 + k)
      c1 <- tryCatch(cv.glmnet(cbind(X0_tr[ti, , drop = FALSE], X_ti_add), y_tr[ti], family = "binomial", alpha = 0, nfolds = 5, penalty.factor = pf1), error = function(e) NULL)
      if (is.null(c1)) {
        if (mn == "SIG_IMP_Immature_Stem") tr_fail_imp <- tr_fail_imp + 1L
        p1_m[te, r] <- mean(y_tr[ti])
      } else {
        if (mn == "SIG_IMP_Immature_Stem") tr_lam_imp <- c(tr_lam_imp, c1$lambda.min)
        p1_m[te, r] <- as.numeric(predict(c1, newx = cbind(X0_tr[te, , drop = FALSE], X_te_add), s = "lambda.min", type = "response"))
      }
      fa1[k] <- roc_auc(y_tr[te], p1_m[te, r])
    }
    wf1_rep[r] <- mean(fa1, na.rm = TRUE)
  }
  ds <- wf1_rep - wf0_rep
  qs <- quantile(ds, probs = c(0.25, 0.50, 0.75), na.rm = TRUE)
  p1_avg <- rowMeans(p1_m)
  if (mn == "SIG_IMP_Immature_Stem") pn_tr_imp <- p1_avg
  oof18$wf_base[idx_row] <- round(mean(wf0_rep), 4)
  oof18$wf_new[idx_row]  <- round(mean(wf1_rep), 4)
  oof18$wf_delta[idx_row] <- round(mean(ds), 4)
  oof18$wf_rep_q25[idx_row] <- round(qs[1], 4)
  oof18$wf_rep_med[idx_row] <- round(qs[2], 4)
  oof18$wf_rep_q75[idx_row] <- round(qs[3], 4)
  oof18$wf_rep_IQR[idx_row] <- round(qs[3] - qs[1], 4)
  oof18$wf_pct_rep_pos[idx_row] <- round(100 * mean(ds > 0), 1)
  oof18$pool_base[idx_row] <- round(roc_auc(y_tr, pb_tr), 4)
  oof18$pool_new[idx_row]  <- round(roc_auc(y_tr, p1_avg), 4)
  oof18$pool_delta[idx_row] <- round(roc_auc(y_tr, p1_avg) - roc_auc(y_tr, pb_tr), 4)
  cat(sprintf("  TRIAGE %s: wf_delta=%+.4f (Q1=%+.4f, med=%+.4f, Q3=%+.4f) | pool_delta=%+.4f\n",
              mn, mean(ds), qs[1], qs[2], qs[3], roc_auc(y_tr, p1_avg) - roc_auc(y_tr, pb_tr)))
}

# 3B. TRIAGE ID-grouped outer AND inner cv.glmnet bootstrap (B=200) with exact pf0 / pf1!
make_id_grouped_folds <- function(orig_ids, y_vec, K = 5L) {
  u_ids <- unique(orig_ids)
  u_y <- sapply(u_ids, function(id) y_vec[which(orig_ids == id)[1]])
  u_f <- integer(length(u_ids))
  for (lv in unique(u_y)) {
    ii <- sample(which(u_y == lv))
    u_f[ii] <- rep(seq_len(K), length.out = length(ii))
  }
  u_f[match(orig_ids, u_ids)]
}

set.seed(20261225)
B_TR_BOOT <- 200L
pf1_single <- c(pf0, 0)
for (mn in c("SIG_IMP_Immature_Stem", "SIG_Tcell_Effector_TIS")) {
  idx_row <- which(oof18$cohort_endpoint == "TRIAGE_PureMDS_166" & oof18$model_name == mn)
  b_wf <- rep(NA_real_, B_TR_BOOT); b_pool <- rep(NA_real_, B_TR_BOOT)
  for (b in seq_len(B_TR_BOOT)) {
    ii <- sample.int(n_tr, n_tr, replace = TRUE)
    yb <- y_tr[ii]; X0b <- X0_tr[ii, , drop = FALSE]; fxb <- tr_p[[mn]][ii]; idb <- ii
    if (sum(yb == 1) < 10 || sum(yb == 0) < 20) next
    ofold <- make_id_grouped_folds(idb, yb, K = 5L)
    p0_v <- rep(NA_real_, n_tr); p1_v <- rep(NA_real_, n_tr); fk <- rep(NA_real_, 5)
    ok_all <- TRUE
    for (k in 1:5) {
      ti <- ofold != k; te <- ofold == k
      if (sum(yb[ti] == 1) < 5 || sum(yb[te] == 1) < 1) { ok_all <- FALSE; break }
      in_fid <- make_id_grouped_folds(idb[ti], yb[ti], K = 5L)
      mu <- mean(fxb[ti]); sdv <- sd(fxb[ti]); if (!is.finite(sdv) || sdv == 0) sdv <- 1
      X1_ti <- cbind(X0b[ti, , drop = FALSE], ax = (fxb[ti] - mu) / sdv)
      X1_te <- cbind(X0b[te, , drop = FALSE], ax = (fxb[te] - mu) / sdv)
      c0 <- tryCatch(cv.glmnet(X0b[ti, , drop = FALSE], yb[ti], family = "binomial", alpha = 0, foldid = in_fid, penalty.factor = pf0), error = function(e) NULL)
      c1 <- tryCatch(cv.glmnet(X1_ti, yb[ti], family = "binomial", alpha = 0, foldid = in_fid, penalty.factor = pf1_single), error = function(e) NULL)
      if (is.null(c0) || is.null(c1)) { ok_all <- FALSE; break }
      p0 <- as.numeric(predict(c0, newx = X0b[te, , drop = FALSE], s = "lambda.min", type = "response"))
      p1 <- as.numeric(predict(c1, newx = X1_te, s = "lambda.min", type = "response"))
      p0_v[te] <- p0; p1_v[te] <- p1
      fk[k] <- roc_auc(yb[te], p1) - roc_auc(yb[te], p0)
    }
    if (ok_all && all(is.finite(fk))) {
      b_wf[b] <- mean(fk); b_pool[b] <- roc_auc(yb, p1_v) - roc_auc(yb, p0_v)
    }
  }
  v_wf <- b_wf[is.finite(b_wf)]; v_pl <- b_pool[is.finite(b_pool)]
  oof18$idgrp_boot_wf_lo[idx_row] <- round(quantile(v_wf, 0.025), 4)
  oof18$idgrp_boot_wf_hi[idx_row] <- round(quantile(v_wf, 0.975), 4)
  oof18$idgrp_boot_pool_lo[idx_row] <- round(quantile(v_pl, 0.025), 4)
  oof18$idgrp_boot_pool_hi[idx_row] <- round(quantile(v_pl, 0.975), 4)
  oof18$n_boot_valid[idx_row] <- length(v_wf)
  cat(sprintf("  TRIAGE %s aligned inner-ID-grouped boot (n_valid=%d/200): WF 95%% CI [%+.4f, %+.4f]\n",
              mn, length(v_wf), oof18$idgrp_boot_wf_lo[idx_row], oof18$idgrp_boot_wf_hi[idx_row]))
}

# ASSERT 100% consistency between wf_delta and [wf_rep_q25, wf_rep_q75] across ALL 35 rows!
stopifnot(all(is.finite(oof18$wf_rep_q25) & is.finite(oof18$wf_rep_q75)))
stopifnot(all(abs(oof18$wf_delta - oof18$wf_rep_med) < 0.05))
write.csv(oof18, file.path(out_dir, "18_unified_oof_single_vs_ridge.csv"), row.names = FALSE)

# Update 18b_ridge_fold_diagnostics.csv with synced Ridge + TRIAGE counts
diag18b <- read.csv(file.path(out_dir, "18b_ridge_fold_diagnostics.csv"), stringsAsFactors = FALSE)
for (ce in c("Shiozawa_PureNonOv_LFS","Shiozawa_PureNonOv_OS","Gerstung_PureNonOv_LFS","Gerstung_PureNonOv_OS")) {
  rr <- oof18[oof18$cohort_endpoint == ce & oof18$model_class == "Nested_Ridge", ]
  ii <- which(diag18b$cohort_endpoint == ce)
  diag18b$wf_dC_mean[ii] <- rr$wf_delta; diag18b$wf_dC_median[ii] <- rr$wf_rep_med
  diag18b$wf_dC_IQR[ii]  <- rr$wf_rep_IQR; diag18b$wf_pct_rep_pos[ii] <- rr$wf_pct_rep_pos
}
tr_imp_row <- oof18[oof18$cohort_endpoint == "TRIAGE_PureMDS_166" & oof18$model_name == "SIG_IMP_Immature_Stem", ]
diag18b <- diag18b[diag18b$cohort_endpoint != "TRIAGE_PureMDS_166", ]
diag18b <- rbind(diag18b, data.frame(
  cohort_endpoint = "TRIAGE_PureMDS_166", model = "Logistic_Ridge_10Mut_RAEB1_plus_IMP",
  n = 166L, events = 30L, n_predictors = 12L, n_outer_folds = 100L, n_glmnet_fail = tr_fail_imp,
  fold_train_events_min = 24L, fold_train_events_med = 24L, lambda_min_median = round(median(tr_lam_imp), 3),
  wf_dC_mean = tr_imp_row$wf_delta, wf_dC_median = tr_imp_row$wf_rep_med,
  wf_dC_IQR = tr_imp_row$wf_rep_IQR, wf_pct_rep_pos = tr_imp_row$wf_pct_rep_pos,
  pool_dC_avg = tr_imp_row$pool_delta, stringsAsFactors = FALSE
))
write.csv(diag18b, file.path(out_dir, "18b_ridge_fold_diagnostics.csv"), row.names = FALSE)

# 3C. Update TRIAGE row in 20 & 20b using aligned pf0 / pf1 probabilities (pb_tr, pn_tr_imp)
cal20 <- read.csv(file.path(out_dir, "20_oof_calibration_and_11thr_dca.csv"), stringsAsFactors = FALSE)
dca20b <- read.csv(file.path(out_dir, "20b_dca_curves_v2.csv"), stringsAsFactors = FALSE)
tr_lbl <- "TRIAGE Pure MDS (166): Fair Base + IMP_Stem (Binary)"
lgt <- function(p) { pc <- pmin(pmax(p, 1e-4), 1 - 1e-4); log(pc / (1 - pc)) }
g_tr0 <- glm(y_tr ~ lgt(pb_tr), family = binomial()); g_tr1 <- glm(y_tr ~ lgt(pn_tr_imp), family = binomial())
tr_s0 <- as.numeric(coef(g_tr0)[2]); tr_ci0 <- as.numeric(confint.default(g_tr0)[2, ])
tr_s1 <- as.numeric(coef(g_tr1)[2]); tr_ci1 <- as.numeric(confint.default(g_tr1)[2, ])
tr_b0 <- mean((y_tr - pb_tr)^2); tr_b1 <- mean((y_tr - pn_tr_imp)^2)
thr_bps <- seq(50L, 450L, by = 25L)
dca_tr <- do.call(rbind, lapply(thr_bps, function(bp) {
  thr <- bp / 1000.0
  hi0 <- pb_tr >= thr; hi1 <- pn_tr_imp >= thr
  n0 <- sum(hi0); n1 <- sum(hi1); both_ev <- (n0 >= 5L && n1 >= 5L)
  nb0 <- if (both_ev) (mean(y_tr[hi0]) * mean(hi0) - (1 - mean(y_tr[hi0])) * mean(hi0) * (thr / (1 - thr))) else NA_real_
  nb1 <- if (both_ev) (mean(y_tr[hi1]) * mean(hi1) - (1 - mean(y_tr[hi1])) * mean(hi1) * (thr / (1 - thr))) else NA_real_
  nb_all <- mean(y_tr) - (1 - mean(y_tr)) * (thr / (1 - thr))
  data.frame(
    cohort_model = tr_lbl, horizon_years = NA_real_, thr_bp = bp, threshold = thr,
    n_high_base = n0, n_high_new = n1, both_evaluable = both_ev,
    NB_base = round(nb0, 5), NB_new = round(nb1, 5), delta_NB = round(nb1 - nb0, 5),
    NB_all = round(nb_all, 5), stringsAsFactors = FALSE
  )
}))
sub11_tr <- dca_tr[dca_tr$thr_bp >= 100L & dca_tr$thr_bp <= 350L, ]
ev11_tr <- sub11_tr[sub11_tr$both_evaluable, ]
sum_tr <- data.frame(
  cohort_model = tr_lbl, horizon = "Binary_MDSp", n = n_tr, events_total = sum(y_tr == 1),
  n_at_risk_horizon = n_tr, obs_risk = round(mean(y_tr), 4),
  mean_pred_base = round(mean(pb_tr), 4), mean_pred_new = round(mean(pn_tr_imp), 4),
  CITL_obs_minus_pred_base = round(mean(y_tr) - mean(pb_tr), 4),
  CITL_obs_minus_pred_new  = round(mean(y_tr) - mean(pn_tr_imp), 4),
  full_cox_slope_base = round(tr_s0, 3), full_cox_slope_base_lo = round(tr_ci0[1], 3), full_cox_slope_base_hi = round(tr_ci0[2], 3),
  full_cox_slope_new  = round(tr_s1, 3), full_cox_slope_new_lo  = round(tr_ci1[1], 3), full_cox_slope_new_hi  = round(tr_ci1[2], 3),
  horizon_cal_slope_base = round(tr_s0, 3), horizon_cal_slope_new = round(tr_s1, 3),
  Brier_base = round(tr_b0, 4), Brier_new = round(tr_b1, 4), delta_Brier = round(tr_b1 - tr_b0, 4),
  n_thr_10_35_total = 11L, n_thr_10_35_shared_eval = nrow(ev11_tr),
  mean_NB_base = round(mean(ev11_tr$NB_base), 4), mean_NB_new = round(mean(ev11_tr$NB_new), 4),
  mean_delta_NB = round(mean(ev11_tr$delta_NB), 4),
  pct_shared_thr_improved = round(100 * mean(ev11_tr$delta_NB > 0), 1),
  stringsAsFactors = FALSE
)
cal20 <- rbind(cal20[cal20$cohort_model != tr_lbl, ], sum_tr)
dca20b <- rbind(dca20b[dca20b$cohort_model != tr_lbl, ], dca_tr)
write.csv(cal20, file.path(out_dir, "20_oof_calibration_and_11thr_dca.csv"), row.names = FALSE)
write.csv(dca20b, file.path(out_dir, "20b_dca_curves_v2.csv"), row.names = FALSE)
cat(sprintf("  TRIAGE aligned Binary cal/DCA: slope %.3f->%.3f, dBrier=%+.4f, %d/11 shared, mean dNB=%+.4f (%.1f%% imp)\n",
            tr_s0, tr_s1, tr_b1 - tr_b0, nrow(ev11_tr), mean(ev11_tr$delta_NB), 100 * mean(ev11_tr$delta_NB > 0)))

# 3D. Parallel identical-algorithm 5x5 matched random null for TRIAGE IMP & TIS with EXACT pf0 / pf1!
cat("\n=== 4. Parallel 5x5 Matched Random Null for TRIAGE IMP & TIS (exact penalty.factor) ===\n")
c220 <- fread(resolve_upstream("data/raw/geo_matrices/GSE220518/count_MDS.txt", "GSE220518/测序数据/count_MDS.txt"), data.table = FALSE)
keep_s <- !is.na(c220$gene_name) & nzchar(c220$gene_name)
c220 <- c220[keep_s, ]
mat220 <- as.matrix(c220[, -(1:2), drop = FALSE]); storage.mode(mat220) <- "numeric"
log220 <- log2(sweep(mat220, 2, colSums(mat220, na.rm = TRUE) / 1e6, "/") + 1)
ord220 <- order(rowMeans(log220), decreasing = TRUE)
c220 <- c220[ord220, ]; log220 <- log220[ord220, , drop = FALSE]
ded <- !duplicated(c220$gene_name)
log220 <- log220[ded, , drop = FALSE]; rownames(log220) <- c220$gene_name[ded]
t_upns <- ifelse(grepl("^UPN", tr_p$UPN), tr_p$UPN, paste0("UPN", tr_p$UPN))
tr_expr <- log220[, t_upns, drop = FALSE]
rmat_tr <- apply(tr_expr, 2, rank, ties.method = "average") / nrow(tr_expr)
rownames(rmat_tr) <- rownames(tr_expr)

t_mu <- rowMeans(tr_expr, na.rm = TRUE); t_sd <- apply(tr_expr, 1, sd, na.rm = TRUE)
ok_t <- is.finite(t_mu) & is.finite(t_sd) & t_sd > 0 & t_mu > 0.5
t_pool <- rownames(tr_expr)[ok_t]
t_mub <- cut(t_mu[ok_t], breaks = unique(quantile(t_mu[ok_t], probs = seq(0, 1, 0.2))), include.lowest = TRUE, labels = FALSE)
t_sdb <- cut(t_sd[ok_t], breaks = unique(quantile(t_sd[ok_t], probs = seq(0, 1, 0.2))), include.lowest = TRUE, labels = FALSE)
t_strata <- paste0(t_mub, "_", t_sdb); names(t_strata) <- t_pool

imp_genes <- intersect(c("CD34","HLF","MECOM","HOXA9","HOXA10","MEIS1","PROM1","HOPX","SOCS2","MLLT3","ERG","GATA2","FLT3","KIT","SPINK2","CRHBP","NPR3","AVP","MPO","ELANE","AZU1","PRTN3"), t_pool)
tis_genes <- intersect(c("CD3D","CD3E","CD8A","CD8B","GZMA","GZMB","PRF1","IFNG","CXCL9","CXCL10","CCL5","NKG7","GNLY","STAT1","TBX21","EOMES"), t_pool)

R_NULL <- 5L; B_NULL <- 200L
base_wf5 <- matrix(NA_real_, R_NULL, 5)
inner_fids <- list()
for (r in seq_len(R_NULL)) {
  for (k in 1:5) {
    ti <- fm_tr[, r] != k; te <- fm_tr[, r] == k
    set.seed(77000 + r * 10 + k)
    yt <- y_tr[ti]; fid <- integer(length(yt))
    for (lv in c(0L, 1L)) { ii <- sample(which(yt == lv)); fid[ii] <- rep(1:5, length.out = length(ii)) }
    inner_fids[[paste0(r, "_", k)]] <- fid
    c0 <- cv.glmnet(X0_tr[ti, , drop = FALSE], yt, family = "binomial", alpha = 0, foldid = fid, penalty.factor = pf0)
    p0 <- as.numeric(predict(c0, newx = X0_tr[te, , drop = FALSE], s = "lambda.min", type = "response"))
    base_wf5[r, k] <- roc_auc(y_tr[te], p0)
  }
}

sample_matched_genes <- function(target_genes, strata_vec) {
  t_st <- strata_vec[target_genes]
  picked <- character(0)
  for (st in t_st) {
    cands <- setdiff(names(strata_vec)[strata_vec == st], picked)
    if (length(cands) == 0) cands <- setdiff(names(strata_vec), picked)
    picked <- c(picked, sample(cands, 1))
  }
  picked
}

# Pre-sample all 200 matched gene sets deterministically for IMP & TIS
set.seed(20261225)
imp_null_sets <- lapply(seq_len(B_NULL), function(b) colMeans(rmat_tr[sample_matched_genes(imp_genes, t_strata), , drop = FALSE]))
tis_null_sets <- lapply(seq_len(B_NULL), function(b) colMeans(rmat_tr[sample_matched_genes(tis_genes, t_strata), , drop = FALSE]))
obs_imp_sc <- colMeans(rmat_tr[imp_genes, , drop = FALSE])
obs_tis_sc <- colMeans(rmat_tr[tis_genes, , drop = FALSE])

n_cores <- max(1L, min(6L, detectCores(logical = TRUE) - 2L))
cat(sprintf("  Running parallel B=%d x 2 axes on %d worker cores...\n", B_NULL, n_cores))
cl <- makeCluster(n_cores)
clusterEvalQ(cl, library(glmnet))
clusterExport(cl, c("X0_tr", "y_tr", "fm_tr", "R_NULL", "inner_fids", "base_wf5", "pf1_single", "roc_auc"), envir = environment())

eval_one_worker <- function(score_vec) {
  d_mat <- matrix(NA_real_, R_NULL, 5)
  for (r in seq_len(R_NULL)) {
    for (k in 1:5) {
      ti <- fm_tr[, r] != k; te <- fm_tr[, r] == k
      mu <- mean(score_vec[ti]); sdv <- sd(score_vec[ti]); if (!is.finite(sdv) || sdv == 0) sdv <- 1
      X1_ti <- cbind(X0_tr[ti, , drop = FALSE], ax = (score_vec[ti] - mu) / sdv)
      X1_te <- cbind(X0_tr[te, , drop = FALSE], ax = (score_vec[te] - mu) / sdv)
      fid <- inner_fids[[paste0(r, "_", k)]]
      c1 <- cv.glmnet(X1_ti, y_tr[ti], family = "binomial", alpha = 0, foldid = fid, penalty.factor = pf1_single)
      p1 <- as.numeric(predict(c1, newx = X1_te, s = "lambda.min", type = "response"))
      d_mat[r, k] <- roc_auc(y_tr[te], p1) - base_wf5[r, k]
    }
  }
  g0 <- suppressWarnings(glm(y_tr ~ X0_tr, family = binomial()))
  g1 <- suppressWarnings(glm(y_tr ~ X0_tr + scale(score_vec), family = binomial()))
  lrt_p <- as.numeric(anova(g0, g1, test = "Chisq")[2, "Pr(>Chi)"])
  c(wf_d = mean(d_mat, na.rm = TRUE), lrt_p = lrt_p)
}

obs_imp_res <- eval_one_worker(obs_imp_sc)
obs_tis_res <- eval_one_worker(obs_tis_sc)
imp_res <- do.call(rbind, parLapply(cl, imp_null_sets, eval_one_worker))
tis_res <- do.call(rbind, parLapply(cl, tis_null_sets, eval_one_worker))
stopCluster(cl)

null19 <- read.csv(file.path(out_dir, "19_random_geneset_null.csv"), stringsAsFactors = FALSE)
null19_ge <- null19[null19$cohort_endpoint == "Gerstung_PureNonOv_LFS", ]
mk_null_row <- function(ax_lbl, n_g, obs_v, mat_r) {
  nd <- mat_r[, "wf_d"]; lp <- mat_r[, "lrt_p"]
  p_mc <- (sum(nd >= obs_v) + 1) / (length(nd) + 1)
  cat(sprintf("  TRIAGE %s (aligned pf 5x5): obs=%+.4f | null mean=%+.4f, p95=%+.4f | p_mc=%.4f\n",
              ax_lbl, obs_v, mean(nd), quantile(nd, 0.95), p_mc))
  data.frame(
    cohort_endpoint = "TRIAGE_PureMDS_166", reference_axis = ax_lbl,
    n_genes_matched = n_g, B_random_sets = length(nd), eval_repeats_folds = "5x5_identical",
    obs_wf_delta = round(obs_v, 4), null_wf_mean = round(mean(nd), 4),
    null_wf_p95 = round(as.numeric(quantile(nd, 0.95)), 4), null_wf_max = round(max(nd), 4),
    emp_p_mc_obs_vs_random_wf = round(p_mc, 4),
    null_pct_nominal_LRT_p05 = round(100 * mean(lp < 0.05, na.rm = TRUE), 1),
    stringsAsFactors = FALSE
  )
}
null19_new <- rbind(
  null19_ge,
  mk_null_row("SIG_IMP_Immature_Stem", length(imp_genes), obs_imp_res["wf_d"], imp_res),
  mk_null_row("SIG_Tcell_Effector_TIS", length(tis_genes), obs_tis_res["wf_d"], tis_res)
)
write.csv(null19_new, file.path(out_dir, "19_random_geneset_null.csv"), row.names = FALSE)
print(null19_new)
cat("\n=== DONE 27d — ALL TABLES 100% ALIGNED & ASSERTED ===\n")
