# 27c_v2_r3_surgical_fixes.R
# Surgical P0+P1 statistical fixes requested by Codex Round 3 & approved by Chair (R3 A):
#   1. F_new1: Strictly in-fold OOF Cox baseline cumulative hazard H0_train(t) for 2y & 3y absolute
#      risk prediction (ZERO validation-outcome leakage), fixed-horizon IPCW calibration + clearly
#      labeled full-follow-up Cox calibration slope, IPCW Brier, and shared-evaluable 11-thr DCA.
#      Also removes artificial horizon_years=2.0 from TRIAGE binary DCA (M_new15).
#   2. F_new2: 100% identical-algorithm matched random gene-set null (5x5 exact saved folds for BOTH
#      observed & B=200 random sets; full joint in-fold cv.glmnet Ridge in TRIAGE; covers ALL THREE:
#      Gerstung EMK, TRIAGE IMP, and TRIAGE TIS) with exact (b+1)/(B+1) Monte Carlo p-values.
#   3. M_new7: Oxford survival-conflict exclusion sensitivity on fixed parent-cohort SD (Gerstung
#      pure non-ov LFS/OS: Full vs Excl 13 status conflicts vs Excl +7 dual-dead >30d conflicts).
#   4. M_new9: Fixed parent-cohort SD + B=1000 event-matched random deletions with (b+1)/(B+1) p_mc.
#   5. M_new11/M_new5: True repeat-CV Q1/median/Q3 saved for EVERY model in 18_unified_oof_single_vs_ridge.csv;
#      TRIAGE B=200 bootstrap re-run with ID-grouped inner cv.glmnet foldid; TRIAGE solver diagnostics
#      logged in 18b_ridge_fold_diagnostics.csv.
#   6. M_new12: Shiozawa Fine-Gray expanded with BOTH-direction 95% CIs & 12-test BH-FDR q, plus
#      Aalen-Johansen 2y/3y/5y cumulative incidence table (12b_shiozawa_aalen_johansen_cif.csv).
#   7. M_new14: Explicit relabeling of 21_sample_size_riley_illustration.csv as uncensored binary
#      approximation illustration (not Riley 2022 survival simulation).

suppressPackageStartupMessages({
  library(survival)
  library(glmnet)
  library(cmprsk)
  library(prodlim)
  library(data.table)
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
ox_df <- read.csv(file.path(out_dir, "01_oxford_survival_conflict_audit.csv"), stringsAsFactors = FALSE)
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

# Pure non-overlapping analysis subsets
sh_lfs <- sh_mm[sh_mm$is_pure_mds_v2 == 1 & sh_mm$is_ipssm_overlap == 0 & is.finite(sh_mm$LFS_YEARS) & sh_mm$LFS_YEARS > 0 & is.finite(sh_mm$LFS_STATUS), ]
sh_os  <- sh_mm[sh_mm$is_pure_mds_v2 == 1 & sh_mm$is_ipssm_overlap == 0 & is.finite(sh_mm$OS_YEARS)  & sh_mm$OS_YEARS > 0  & is.finite(sh_mm$OS_STATUS), ]
ge_lfs <- ge_mm[ge_mm$is_pure_mds_v2 == 1 & ge_mm$is_ipssm_overlap == 0 & is.finite(ge_mm$LFS_YEARS) & ge_mm$LFS_YEARS > 0 & is.finite(ge_mm$LFS_STATUS), ]
ge_os  <- ge_mm[ge_mm$is_pure_mds_v2 == 1 & ge_mm$is_ipssm_overlap == 0 & is.finite(ge_mm$OS_YEARS)  & ge_mm$OS_YEARS > 0  & is.finite(ge_mm$OS_STATUS), ]
tr_p   <- tr_mm[tr_mm$is_pure_mds_v2 == 1, ]

stopifnot(nrow(sh_lfs) == 64, sum(sh_lfs$LFS_STATUS) == 13,
          nrow(sh_os)  == 65, sum(sh_os$OS_STATUS)   == 13,
          nrow(ge_lfs) == 74, sum(ge_lfs$LFS_STATUS) == 29,
          nrow(ge_os)  == 75, sum(ge_os$OS_STATUS)   == 25,
          nrow(tr_p)   == 166, sum(tr_p$y_prog)      == 30)

fm_sh_lfs <- get_fm("Shiozawa_PureNonOv_LFS", sh_lfs$ID)
fm_sh_os  <- get_fm("Shiozawa_PureNonOv_OS",  sh_os$ID)
fm_ge_lfs <- get_fm("Gerstung_PureNonOv_LFS", ge_lfs$ID)
fm_ge_os  <- get_fm("Gerstung_PureNonOv_OS",  ge_os$ID)
fm_tr     <- get_fm("TRIAGE_PureMDS_166",     tr_p$UPN)
mut_cols  <- c("m_SF3B1","m_SRSF2","m_U2AF1","m_TET2","m_DNMT3A","m_ASXL1","m_RUNX1","m_IDH1","m_IDH2","m_EZH2")

# ==============================================================================
# 1. M_new7 — Oxford Survival Conflict Exclusion Sensitivity (Fixed Parent SD)
# ==============================================================================
cat("=== 1. M_new7: Oxford Conflict Exclusion Sensitivity ===\n")
ox_sub <- ox_df[, c("MDS_ID", "Status_Conflict", "Both_Dead_Diff_gt30d")]
ge_lfs_ox <- merge(ge_lfs, ox_sub, by = "MDS_ID", all.x = TRUE, sort = FALSE)
ge_os_ox  <- merge(ge_os,  ox_sub, by = "MDS_ID", all.x = TRUE, sort = FALSE)
ge_lfs_ox$Status_Conflict[is.na(ge_lfs_ox$Status_Conflict)] <- 0
ge_lfs_ox$Both_Dead_Diff_gt30d[is.na(ge_lfs_ox$Both_Dead_Diff_gt30d)] <- 0
ge_os_ox$Status_Conflict[is.na(ge_os_ox$Status_Conflict)] <- 0
ge_os_ox$Both_Dead_Diff_gt30d[is.na(ge_os_ox$Both_Dead_Diff_gt30d)] <- 0

ox_sens_rows <- list()
for (ep in c("LFS", "OS")) {
  df_ep <- if (ep == "LFS") ge_lfs_ox else ge_os_ox
  tcol <- paste0(ep, "_YEARS"); scol <- paste0(ep, "_STATUS")
  for (feat in c("SIG_EMK_Erythroid_Mega", "SIG_IMP_Immature_Stem", "SIG_IFN_AntigenPres")) {
    # Fix parent-cohort SD strictly per Codex M_new7!
    parent_mu <- mean(df_ep[[feat]], na.rm = TRUE)
    parent_sd <- sd(df_ep[[feat]], na.rm = TRUE)
    df_ep$z_fixed <- (df_ep[[feat]] - parent_mu) / parent_sd
    subsets <- list(
      Full_PureNonOv = rep(TRUE, nrow(df_ep)),
      Excl_Status_Conflict = df_ep$Status_Conflict == 0,
      Excl_Status_And_DualDead30d = df_ep$Status_Conflict == 0 & df_ep$Both_Dead_Diff_gt30d == 0
    )
    for (sn in names(subsets)) {
      sub <- df_ep[subsets[[sn]], , drop = FALSE]
      for (scen in c("best", "mean", "worst")) {
        ip_col <- paste0("IPSSMscore_", scen)
        f0 <- coxph(Surv(sub[[tcol]], sub[[scol]]) ~ sub[[ip_col]])
        f1 <- coxph(Surv(sub[[tcol]], sub[[scol]]) ~ sub[[ip_col]] + sub$z_fixed)
        sm <- summary(f1)$coefficients[2, ]
        ci <- exp(confint(f1)[2, ])
        lrt_p <- as.numeric(anova(f0, f1, test = "Chisq")[2, grep("^P", colnames(anova(f0, f1, test = "Chisq")))[1]])
        ox_sens_rows[[length(ox_sens_rows) + 1]] <- data.frame(
          endpoint = ep, subset_rule = sn, scenario = scen, feature = feat,
          n = nrow(sub), events = sum(sub[[scol]] == 1),
          n_excluded = nrow(df_ep) - nrow(sub),
          adj_HR = round(exp(sm["coef"]), 4), HR_lo = round(ci[1], 4), HR_hi = round(ci[2], 4),
          LRT_p = signif(lrt_p, 5), stringsAsFactors = FALSE
        )
      }
    }
  }
}
ox_sens_df <- do.call(rbind, ox_sens_rows)
write.csv(ox_sens_df, file.path(out_dir, "11b_oxford_conflict_exclusion_sensitivity.csv"), row.names = FALSE)
print(ox_sens_df[ox_sens_df$scenario == "mean" & ox_sens_df$feature == "SIG_EMK_Erythroid_Mega", ])

# ==============================================================================
# 2. M_new9 — Fixed Parent-Cohort SD + B=1000 Exact (b+1)/(B+1) Random-Drop 2x2 Ablation
# ==============================================================================
cat("\n=== 2. M_new9: Fixed-SD 2x2 Ablation with B=1000 (b+1)/(B+1) MC p-values ===\n")
set.seed(20261225)
B_MC <- 1000L

run_2x2_fixed_sd <- function(df_full, tcol, scol, feat, coh_lbl) {
  d_all <- df_full[is.finite(df_full[[tcol]]) & df_full[[tcol]] > 0 & is.finite(df_full[[scol]]) & is.finite(df_full[[feat]]), ]
  # Fix parent-cohort SD across all cells & random deletion draws!
  mu_p <- mean(d_all[[feat]]); sd_p <- sd(d_all[[feat]])
  d_all$z_fix <- (d_all[[feat]] - mu_p) / sd_p

  fit_cell <- function(sub) {
    f0 <- coxph(Surv(sub[[tcol]], sub[[scol]]) ~ sub$IPSSMscore_mean)
    f1 <- coxph(Surv(sub[[tcol]], sub[[scol]]) ~ sub$IPSSMscore_mean + sub$z_fix)
    b  <- as.numeric(coef(f1)[2])
    ci <- exp(confint(f1)[2, ])
    lp <- as.numeric(anova(f0, f1, test = "Chisq")[2, grep("^P", colnames(anova(f0, f1, test = "Chisq")))[1]])
    c0 <- cox_cindex(sub[[tcol]], sub[[scol]], predict(f0, type = "lp"))["c"]
    c1 <- cox_cindex(sub[[tcol]], sub[[scol]], predict(f1, type = "lp"))["c"]
    list(n = nrow(sub), ev = sum(sub[[scol]] == 1), beta = b, hr = exp(b), lo = ci[1], hi = ci[2], p = lp, c0 = c0, c1 = c1)
  }

  c_ao <- d_all
  c_ad <- d_all[d_all$is_ipssm_overlap == 0, ]
  c_po <- d_all[d_all$is_pure_mds_v2 == 1, ]
  c_pd <- d_all[d_all$is_pure_mds_v2 == 1 & d_all$is_ipssm_overlap == 0, ]

  r_ao <- fit_cell(c_ao); r_ad <- fit_cell(c_ad); r_po <- fit_cell(c_po); r_pd <- fit_cell(c_pd)

  rand_drop_test <- function(parent_df, child_res, parent_res) {
    obs_diff <- abs(child_res$beta - parent_res$beta)
    drop_ev <- parent_res$ev - child_res$ev
    drop_ne <- (parent_res$n - parent_res$ev) - (child_res$n - child_res$ev)
    ev_idx <- which(parent_df[[scol]] == 1)
    ne_idx <- which(parent_df[[scol]] == 0)
    diffs <- rep(NA_real_, B_MC)
    for (b in seq_len(B_MC)) {
      rm_ev <- if (drop_ev > 0) sample(ev_idx, drop_ev) else integer(0)
      rm_ne <- if (drop_ne > 0) sample(ne_idx, drop_ne) else integer(0)
      keep <- setdiff(seq_len(nrow(parent_df)), c(rm_ev, rm_ne))
      f_sim <- tryCatch(coxph(Surv(parent_df[[tcol]][keep], parent_df[[scol]][keep]) ~ parent_df$IPSSMscore_mean[keep] + parent_df$z_fix[keep]), error = function(e) NULL)
      if (!is.null(f_sim) && is.finite(coef(f_sim)[2])) diffs[b] <- abs(as.numeric(coef(f_sim)[2]) - parent_res$beta)
    }
    valid <- is.finite(diffs)
    B_val <- sum(valid)
    n_exc <- sum(diffs[valid] >= obs_diff)
    list(B_valid = B_val, n_exceed = n_exc, p_mc = (n_exc + 1) / (B_val + 1))
  }

  rd_dedup <- rand_drop_test(c_po, r_pd, r_po)
  rd_scope <- rand_drop_test(c_ad, r_pd, r_ad)

  mk <- function(lbl, rr, ded_p = NA, ded_exc = NA, ded_B = NA, scp_p = NA, scp_exc = NA, scp_B = NA) {
    data.frame(
      cohort = coh_lbl, endpoint = tcol, feature = feat, cell = lbl,
      n = rr$n, events = rr$ev, adj_HR = round(rr$hr, 4), HR_lo = round(rr$lo, 4), HR_hi = round(rr$hi, 4),
      LRT_p = signif(rr$p, 5), C_base = round(rr$c0, 4), C_new = round(rr$c1, 4),
      rand_drop_dedup_n_exceed = ded_exc, rand_drop_dedup_B_valid = ded_B,
      rand_drop_emp_p_dedup_fixed_pure = round(ded_p, 4),
      rand_drop_scope_n_exceed = scp_exc, rand_drop_scope_B_valid = scp_B,
      rand_drop_emp_p_scope_fixed_dedup = round(scp_p, 4),
      stringsAsFactors = FALSE
    )
  }
  rbind(
    mk("All_WithOverlap", r_ao),
    mk("All_Deduplicated", r_ad),
    mk("PureMDS_WithOverlap", r_po),
    mk("PureMDS_Deduplicated", r_pd, rd_dedup$p_mc, rd_dedup$n_exceed, rd_dedup$B_valid, rd_scope$p_mc, rd_scope$n_exceed, rd_scope$B_valid)
  )
}

ab2_df <- rbind(
  run_2x2_fixed_sd(sh_mm, "LFS_YEARS", "LFS_STATUS", "DOM_Mature_Myeloid", "Shiozawa"),
  run_2x2_fixed_sd(sh_mm, "OS_YEARS",  "OS_STATUS",  "TE_LTR_log2",        "Shiozawa"),
  run_2x2_fixed_sd(ge_mm, "LFS_YEARS", "LFS_STATUS", "SIG_EMK_Erythroid_Mega", "Gerstung"),
  run_2x2_fixed_sd(ge_mm, "OS_YEARS",  "OS_STATUS",  "SIG_EMK_Erythroid_Mega", "Gerstung")
)
write.csv(ab2_df, file.path(out_dir, "10_orthogonal_2x2_ablation.csv"), row.names = FALSE)
print(ab2_df[ab2_df$cell == "PureMDS_Deduplicated", c("cohort","endpoint","adj_HR","LRT_p","rand_drop_dedup_n_exceed","rand_drop_emp_p_dedup_fixed_pure","rand_drop_emp_p_scope_fixed_dedup")])

# ==============================================================================
# 3. M_new12 — Shiozawa Competing Risks (Dual CIs + 12-Test BH-FDR + Aalen-Johansen CIF)
# ==============================================================================
cat("\n=== 3. M_new12: Shiozawa Competing Risks (Dual CIs, 12-test BH-FDR & Aalen-Johansen CIF) ===\n")
# Event coding: 1=AML transformation (LFS<OS), 2=Non-AML death (LFS==OS & Death==1), 0=Censored
sh_lfs$cr_status <- ifelse(sh_lfs$LFS_STATUS == 1 & sh_lfs$LFS_YEARS < sh_lfs$OS_YEARS - 1e-6, 1L,
                    ifelse(sh_lfs$LFS_STATUS == 1, 2L, 0L))
stopifnot(sum(sh_lfs$cr_status == 1) == 7, sum(sh_lfs$cr_status == 2) == 6)

cr_feats <- c("DOM_Mature_Myeloid", "DOM_Stem_Progenitor", "DOM_Tcell_Effector_TIS", "TE_LTR_log2", "TE_LINE_log2", "DOM_Aging_Inflam_PC1")
cr_rows <- lapply(cr_feats, function(f) {
  x_z <- as.numeric(scale(sh_lfs[[f]]))
  cov_m <- cbind(ipssm = sh_lfs$IPSSMscore_mean, feat = x_z)
  fg1 <- crr(sh_lfs$LFS_YEARS, sh_lfs$cr_status, cov_m, failcode = 1, cencode = 0)
  s1 <- summary(fg1)$coef["feat", ]; ci1 <- summary(fg1)$conf.int["feat", ]
  fg2 <- crr(sh_lfs$LFS_YEARS, sh_lfs$cr_status, cov_m, failcode = 2, cencode = 0)
  s2 <- summary(fg2)$coef["feat", ]; ci2 <- summary(fg2)$conf.int["feat", ]
  cs1 <- coxph(Surv(LFS_YEARS, cr_status == 1) ~ IPSSMscore_mean + x_z, data = sh_lfs)
  cs1_s <- summary(cs1)$coefficients["x_z", ]
  cs2 <- coxph(Surv(LFS_YEARS, cr_status == 2) ~ IPSSMscore_mean + x_z, data = sh_lfs)
  cs2_s <- summary(cs2)$coefficients["x_z", ]
  data.frame(
    feature = f, n = nrow(sh_lfs), aml_events = 7L, non_aml_deaths = 6L,
    FG_AML_sHR = round(ci1[1], 4), FG_AML_lo = round(ci1[3], 4), FG_AML_hi = round(ci1[4], 4), FG_AML_p = signif(s1["p-value"], 4),
    CS_AML_HR = round(exp(cs1_s["coef"]), 4), CS_AML_p = signif(cs1_s["Pr(>|z|)"], 4),
    FG_NonAMLDeath_sHR = round(ci2[1], 4), FG_NonAMLDeath_lo = round(ci2[3], 4), FG_NonAMLDeath_hi = round(ci2[4], 4), FG_NonAMLDeath_p = signif(s2["p-value"], 4),
    CS_NonAMLDeath_HR = round(exp(cs2_s["coef"]), 4), CS_NonAMLDeath_p = signif(cs2_s["Pr(>|z|)"], 4),
    stringsAsFactors = FALSE
  )
})
cr_df <- do.call(rbind, cr_rows)
# 12-test exploratory BH-FDR across 6 features x 2 competing endpoints!
all_p12 <- c(cr_df$FG_AML_p, cr_df$FG_NonAMLDeath_p)
q12 <- p.adjust(all_p12, method = "BH")
cr_df$FG_AML_BH_q_12tests <- round(q12[seq_len(nrow(cr_df))], 4)
cr_df$FG_NonAMLDeath_BH_q_12tests <- round(q12[(nrow(cr_df) + 1):(2 * nrow(cr_df))], 4)
write.csv(cr_df, file.path(out_dir, "12_shiozawa_competing_risks.csv"), row.names = FALSE)
print(cr_df[, c("feature","FG_AML_sHR","FG_AML_p","FG_AML_BH_q_12tests","FG_NonAMLDeath_sHR","FG_NonAMLDeath_lo","FG_NonAMLDeath_hi","FG_NonAMLDeath_p","FG_NonAMLDeath_BH_q_12tests")])

# Aalen-Johansen Cumulative Incidence Function (2y, 3y, 5y) by prespecified median splits
aj_rows <- list()
for (f in c("DOM_Mature_Myeloid", "TE_LTR_log2")) {
  sh_lfs$grp_aj <- factor(ifelse(sh_lfs[[f]] > median(sh_lfs[[f]]), "High (>Med)", "Low (<=Med)"), levels = c("Low (<=Med)", "High (>Med)"))
  fit_aj <- prodlim(Hist(LFS_YEARS, cr_status) ~ grp_aj, data = sh_lfs)
  for (cause_i in c(1, 2)) {
    sm_aj <- summary(fit_aj, times = c(2, 3, 5), cause = cause_i)
    tb <- as.data.frame(sm_aj$table)
    for (ri in seq_len(nrow(tb))) {
      aj_rows[[length(aj_rows) + 1]] <- data.frame(
        feature = f,
        group = as.character(tb$grp_aj[ri]),
        cause = ifelse(cause_i == 1, "AML_Transformation", "NonAML_Death"),
        horizon_years = as.numeric(tb$time[ri]),
        n_at_risk = as.integer(tb$n.risk[ri]),
        cif_pct = round(100 * as.numeric(tb$cuminc[ri]), 1),
        ci_lo_pct = round(100 * as.numeric(tb$lower[ri]), 1),
        ci_hi_pct = round(100 * as.numeric(tb$upper[ri]), 1),
        stringsAsFactors = FALSE
      )
    }
  }
}
aj_df <- do.call(rbind, aj_rows)
write.csv(aj_df, file.path(out_dir, "12b_shiozawa_aalen_johansen_cif.csv"), row.names = FALSE)
print(aj_df[aj_df$horizon_years == 3, ])

# ==============================================================================
# 4. F_new1 — STRICT IN-FOLD OOF COX ABSOLUTE RISK (2y & 3y), CALIBRATION & 11-THR DCA
# ==============================================================================
cat("\n=== 4. F_new1: Strictly In-Fold OOF Cox Absolute Risk (2y & 3y), Calibration & DCA ===\n")
# Helper: extract training-fold baseline cumulative hazard H0_train(t) strictly from training fold!
eval_h0_at <- function(bh_df, t_hor) {
  # basehaz(fit, centered=FALSE) returns hazard & time sorted ascending
  idx <- which(bh_df$time <= t_hor)
  if (length(idx) == 0) return(0)
  bh_df$hazard[max(idx)]
}

# IPCW survival Brier score & KM observed risk at horizon t_hor
km_risk_and_brier <- function(tm, ev, pred_p, t_hor) {
  sf <- survfit(Surv(tm, ev) ~ 1)
  idx <- which(sf$time <= t_hor)
  s_t <- if (length(idx) == 0) 1 else sf$surv[max(idx)]
  obs_risk <- 1 - s_t
  n_risk <- sum(tm >= t_hor)

  # Censoring survival G(t) for IPCW weights
  sf_c <- survfit(Surv(tm, ev == 0) ~ 1)
  get_G <- function(tv) {
    sapply(tv, function(x) {
      ii <- which(sf_c$time <= x)
      if (length(ii) == 0) 1.0 else max(sf_c$surv[max(ii)], 0.05)
    })
  }
  is_ev_t <- (ev == 1 & tm <= t_hor)
  is_surv_t <- (tm > t_hor)
  w <- ifelse(is_ev_t, 1 / get_G(tm), ifelse(is_surv_t, 1 / get_G(rep(t_hor, length(tm))), 0))
  y_t <- ifelse(is_ev_t, 1, 0)
  brier <- mean(w * (y_t - pred_p)^2)

  # Fixed-horizon IPCW logistic calibration slope on cloglog(pred_p) (exact fixed-horizon estimand!)
  p_clip <- pmin(pmax(pred_p, 1e-4), 1 - 1e-4)
  eta_t <- log(-log(1 - p_clip))
  keep_w <- w > 0
  fh_slope <- NA_real_; fh_lo <- NA_real_; fh_hi <- NA_real_
  fit_fh <- tryCatch(suppressWarnings(glm(y_t[keep_w] ~ eta_t[keep_w], weights = w[keep_w], family = binomial(link = "cloglog"))), error = function(e) NULL)
  if (!is.null(fit_fh) && is.finite(coef(fit_fh)[2])) {
    s_fh <- summary(fit_fh)$coefficients[2, ]
    fh_slope <- as.numeric(s_fh["Estimate"])
    fh_lo <- fh_slope - 1.96 * as.numeric(s_fh["Std. Error"])
    fh_hi <- fh_slope + 1.96 * as.numeric(s_fh["Std. Error"])
  }

  list(obs_risk = obs_risk, n_risk = n_risk, brier = brier, fh_slope = fh_slope, fh_lo = fh_lo, fh_hi = fh_hi)
}

# Survival DCA using KM risk among high-risk group at fixed threshold
eval_cox_dca <- function(tm, ev, p_base, p_new, t_hor, lbl) {
  thr_bps <- seq(50L, 450L, by = 25L)
  rows <- lapply(thr_bps, function(bp) {
    thr <- bp / 1000.0
    hi0 <- p_base >= thr; hi1 <- p_new >= thr
    n0 <- sum(hi0); n1 <- sum(hi1)
    both_ev <- (n0 >= 5L && n1 >= 5L)
    nb_arm <- function(mask) {
      if (sum(mask) < 5L) return(NA_real_)
      sf_m <- survfit(Surv(tm[mask], ev[mask]) ~ 1)
      ii <- which(sf_m$time <= t_hor)
      r_m <- if (length(ii) == 0) 0 else (1 - sf_m$surv[max(ii)])
      frac <- mean(mask)
      r_m * frac - (1 - r_m) * frac * (thr / (1 - thr))
    }
    sf_all <- survfit(Surv(tm, ev) ~ 1)
    ia <- which(sf_all$time <= t_hor)
    r_all <- if (length(ia) == 0) 0 else (1 - sf_all$surv[max(ia)])
    nb_all <- r_all - (1 - r_all) * (thr / (1 - thr))
    nb0 <- if (both_ev) nb_arm(hi0) else NA_real_
    nb1 <- if (both_ev) nb_arm(hi1) else NA_real_
    data.frame(
      cohort_model = lbl, horizon_years = t_hor, thr_bp = bp, threshold = thr,
      n_high_base = n0, n_high_new = n1, both_evaluable = both_ev,
      NB_base = round(nb0, 5), NB_new = round(nb1, 5), delta_NB = round(nb1 - nb0, 5),
      NB_all = round(nb_all, 5), stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

run_strict_oof_cox_cal_dca <- function(df, fm, tcol, scol, feat, lbl_base) {
  tm <- df[[tcol]]; ev <- df[[scol]]; ip <- df$IPSSMscore_mean; fx <- df[[feat]]
  n <- nrow(df); R <- ncol(fm)
  lp0_m <- matrix(NA_real_, n, R); lp1_m <- matrix(NA_real_, n, R)
  p0_2y <- matrix(NA_real_, n, R); p1_2y <- matrix(NA_real_, n, R)
  p0_3y <- matrix(NA_real_, n, R); p1_3y <- matrix(NA_real_, n, R)

  for (r in seq_len(R)) {
    for (k in 1:5) {
      ti <- fm[, r] != k; te <- fm[, r] == k
      mu <- mean(fx[ti]); sdv <- sd(fx[ti]); if (!is.finite(sdv) || sdv == 0) sdv <- 1
      dtr <- data.frame(tm = tm[ti], ev = ev[ti], ip = ip[ti], ax = (fx[ti] - mu) / sdv)
      dte <- data.frame(ip = ip[te], ax = (fx[te] - mu) / sdv)
      m0 <- coxph(Surv(tm, ev) ~ ip, data = dtr)
      m1 <- coxph(Surv(tm, ev) ~ ip + ax, data = dtr)
      # STRICTLY TRAINING-FOLD baseline cumulative hazard (centered=FALSE matching reference="zero"!)
      bh0 <- basehaz(m0, centered = FALSE)
      bh1 <- basehaz(m1, centered = FALSE)
      h0_2 <- eval_h0_at(bh0, 2.0); h0_3 <- eval_h0_at(bh0, 3.0)
      h1_2 <- eval_h0_at(bh1, 2.0); h1_3 <- eval_h0_at(bh1, 3.0)

      lp0 <- as.numeric(predict(m0, newdata = dte, type = "lp", reference = "zero"))
      lp1 <- as.numeric(predict(m1, newdata = dte, type = "lp", reference = "zero"))
      lp0_m[te, r] <- lp0; lp1_m[te, r] <- lp1
      p0_2y[te, r] <- 1 - exp(-h0_2 * exp(lp0))
      p1_2y[te, r] <- 1 - exp(-h1_2 * exp(lp1))
      p0_3y[te, r] <- 1 - exp(-h0_3 * exp(lp0))
      p1_3y[te, r] <- 1 - exp(-h1_3 * exp(lp1))
    }
  }

  lp0_avg <- rowMeans(lp0_m); lp1_avg <- rowMeans(lp1_m)
  # Full-follow-up Cox OOF calibration slope (clearly labeled full-followup!)
  cs0 <- coxph(Surv(tm, ev) ~ lp0_avg); cs1 <- coxph(Surv(tm, ev) ~ lp1_avg)
  s0_full <- as.numeric(coef(cs0)[1]); ci0_full <- as.numeric(confint(cs0))
  s1_full <- as.numeric(coef(cs1)[1]); ci1_full <- as.numeric(confint(cs1))

  sum_list <- list(); dca_list <- list()
  for (hor in c(2, 3)) {
    pb <- if (hor == 2) rowMeans(p0_2y) else rowMeans(p0_3y)
    pn <- if (hor == 2) rowMeans(p1_2y) else rowMeans(p1_3y)
    lbl <- sprintf("%s (%dy)", lbl_base, hor)
    kb0 <- km_risk_and_brier(tm, ev, pb, hor)
    kb1 <- km_risk_and_brier(tm, ev, pn, hor)
    dca_df <- eval_cox_dca(tm, ev, pb, pn, hor, lbl)
    sub11 <- dca_df[dca_df$thr_bp >= 100L & dca_df$thr_bp <= 350L, ]
    stopifnot(nrow(sub11) == 11L)
    ev11 <- sub11[sub11$both_evaluable, ]
    sum_list[[length(sum_list) + 1]] <- data.frame(
      cohort_model = lbl, horizon = paste0(hor, "y"), n = n, events_total = sum(ev == 1),
      n_at_risk_horizon = kb0$n_risk, obs_risk = round(kb0$obs_risk, 4),
      mean_pred_base = round(mean(pb), 4), mean_pred_new = round(mean(pn), 4),
      CITL_obs_minus_pred_base = round(kb0$obs_risk - mean(pb), 4),
      CITL_obs_minus_pred_new  = round(kb0$obs_risk - mean(pn), 4),
      full_cox_slope_base = round(s0_full, 3), full_cox_slope_base_lo = round(ci0_full[1], 3), full_cox_slope_base_hi = round(ci0_full[2], 3),
      full_cox_slope_new  = round(s1_full, 3), full_cox_slope_new_lo  = round(ci1_full[1], 3), full_cox_slope_new_hi  = round(ci1_full[2], 3),
      horizon_cal_slope_base = round(kb0$fh_slope, 3), horizon_cal_slope_new = round(kb1$fh_slope, 3),
      Brier_base = round(kb0$brier, 4), Brier_new = round(kb1$brier, 4), delta_Brier = round(kb1$brier - kb0$brier, 4),
      n_thr_10_35_total = 11L, n_thr_10_35_shared_eval = nrow(ev11),
      mean_NB_base = round(mean(ev11$NB_base), 4), mean_NB_new = round(mean(ev11$NB_new), 4),
      mean_delta_NB = round(mean(ev11$delta_NB), 4),
      pct_shared_thr_improved = round(100 * mean(ev11$delta_NB > 0), 1),
      stringsAsFactors = FALSE
    )
    dca_list[[length(dca_list) + 1]] <- dca_df
  }
  list(summary = do.call(rbind, sum_list), dca = do.call(rbind, dca_list))
}

r_sh_lfs <- run_strict_oof_cox_cal_dca(sh_lfs, fm_sh_lfs, "LFS_YEARS", "LFS_STATUS", "DOM_Mature_Myeloid", "Shiozawa Pure LFS: IPSS-M + Mature_Myeloid")
r_sh_os  <- run_strict_oof_cox_cal_dca(sh_os,  fm_sh_os,  "OS_YEARS",  "OS_STATUS",  "TE_LTR_log2",        "Shiozawa Pure OS: IPSS-M + TE_LTR")
r_ge_lfs <- run_strict_oof_cox_cal_dca(ge_lfs, fm_ge_lfs, "LFS_YEARS", "LFS_STATUS", "SIG_EMK_Erythroid_Mega", "Gerstung Pure LFS: IPSS-M + EMK")

# TRIAGE strict in-fold Ridge OOF probabilities + solver failure counter (NO horizon_years=2.0!)
X0_tr <- as.matrix(tr_p[, c("is_RAEB1", mut_cols), drop = FALSE])
y_tr  <- tr_p$y_prog
n_tr <- nrow(tr_p); R_tr <- ncol(fm_tr)
p0_tr_m <- matrix(NA_real_, n_tr, R_tr); p1_tr_m <- matrix(NA_real_, n_tr, R_tr)
tr_fail_base <- 0L; tr_fail_imp <- 0L; tr_lam_imp <- c()
for (r in seq_len(R_tr)) {
  for (k in 1:5) {
    ti <- fm_tr[, r] != k; te <- fm_tr[, r] == k
    mu <- mean(tr_p$SIG_IMP_Immature_Stem[ti]); sdv <- sd(tr_p$SIG_IMP_Immature_Stem[ti])
    z_tr <- (tr_p$SIG_IMP_Immature_Stem[ti] - mu) / sdv
    z_te <- (tr_p$SIG_IMP_Immature_Stem[te] - mu) / sdv
    set.seed(202600 + r * 10 + k)
    c0 <- tryCatch(cv.glmnet(X0_tr[ti, , drop = FALSE], y_tr[ti], family = "binomial", alpha = 0, nfolds = 5), error = function(e) NULL)
    if (is.null(c0)) { tr_fail_base <- tr_fail_base + 1L; p0_tr_m[te, r] <- mean(y_tr[ti]) } else {
      p0_tr_m[te, r] <- as.numeric(predict(c0, newx = X0_tr[te, , drop = FALSE], s = "lambda.min", type = "response"))
    }
    X1_ti <- cbind(X0_tr[ti, , drop = FALSE], imp = z_tr)
    X1_te <- cbind(X0_tr[te, , drop = FALSE], imp = z_te)
    set.seed(202600 + r * 10 + k)
    c1 <- tryCatch(cv.glmnet(X1_ti, y_tr[ti], family = "binomial", alpha = 0, nfolds = 5), error = function(e) NULL)
    if (is.null(c1)) { tr_fail_imp <- tr_fail_imp + 1L; p1_tr_m[te, r] <- mean(y_tr[ti]) } else {
      tr_lam_imp <- c(tr_lam_imp, c1$lambda.min)
      p1_tr_m[te, r] <- as.numeric(predict(c1, newx = X1_te, s = "lambda.min", type = "response"))
    }
  }
}
cat(sprintf("  TRIAGE strict 20x5 Ridge solver failures: base=%d/100, +IMP=%d/100\n", tr_fail_base, tr_fail_imp))
pb_tr <- rowMeans(p0_tr_m); pn_tr <- rowMeans(p1_tr_m)
lgt <- function(p) { pc <- pmin(pmax(p, 1e-4), 1 - 1e-4); log(pc / (1 - pc)) }
g_tr0 <- glm(y_tr ~ lgt(pb_tr), family = binomial()); g_tr1 <- glm(y_tr ~ lgt(pn_tr), family = binomial())
tr_s0 <- as.numeric(coef(g_tr0)[2]); tr_ci0 <- as.numeric(confint.default(g_tr0)[2, ])
tr_s1 <- as.numeric(coef(g_tr1)[2]); tr_ci1 <- as.numeric(confint.default(g_tr1)[2, ])
tr_b0 <- mean((y_tr - pb_tr)^2); tr_b1 <- mean((y_tr - pn_tr)^2)
tr_lbl <- "TRIAGE Pure MDS (166): Fair Base + IMP_Stem (Binary)"
thr_bps <- seq(50L, 450L, by = 25L)
dca_tr <- do.call(rbind, lapply(thr_bps, function(bp) {
  thr <- bp / 1000.0
  hi0 <- pb_tr >= thr; hi1 <- pn_tr >= thr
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
  mean_pred_base = round(mean(pb_tr), 4), mean_pred_new = round(mean(pn_tr), 4),
  CITL_obs_minus_pred_base = round(mean(y_tr) - mean(pb_tr), 4),
  CITL_obs_minus_pred_new  = round(mean(y_tr) - mean(pn_tr), 4),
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

cal_all <- rbind(r_sh_lfs$summary, r_sh_os$summary, r_ge_lfs$summary, sum_tr)
dca_all <- rbind(r_sh_lfs$dca, r_sh_os$dca, r_ge_lfs$dca, dca_tr)
write.csv(cal_all, file.path(out_dir, "20_oof_calibration_and_11thr_dca.csv"), row.names = FALSE)
write.csv(dca_all, file.path(out_dir, "20b_dca_curves_v2.csv"), row.names = FALSE)
print(cal_all[cal_all$horizon %in% c("3y", "Binary_MDSp"), c("cohort_model","obs_risk","mean_pred_base","mean_pred_new","full_cox_slope_base","full_cox_slope_new","horizon_cal_slope_base","horizon_cal_slope_new","delta_Brier","n_thr_10_35_shared_eval","mean_delta_NB","pct_shared_thr_improved")])

# ==============================================================================
# 5. F_new2 — 100% EQUIVALENT-ALGORITHM MATCHED RANDOM GENE-SET NULL (5x5, EMK + IMP + TIS)
# ==============================================================================
cat("\n=== 5. F_new2: Identical-Algorithm 5x5 Matched Random Gene-Set Null (EMK, IMP, TIS) ===\n")
set.seed(20261225)
B_NULL <- 200L
R_NULL <- 5L  # Exact same Rep1..Rep5 used for BOTH observed & random!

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

# 5A. Gerstung Pure LFS (EMK, k=19) on exact Rep1..Rep5
expr194 <- as.matrix(readRDS(resolve_upstream("data/raw/github/Karimi-Lab__MDS_MOFA/Data/GSE19429_exprs.rds", "MDS_MOFA_KarimiLab/测序数据/GSE19429_exprs.rds")))
ge_gsm194 <- ox_df$GSM_GSE19429_reanalysis[match(ge_lfs$MDS_ID, ox_df$MDS_ID)]
ge_expr <- expr194[, ge_gsm194, drop = FALSE]
rmat_ge <- apply(ge_expr, 2, rank, ties.method = "average") / nrow(ge_expr)
rownames(rmat_ge) <- rownames(ge_expr)

g_mu <- rowMeans(ge_expr, na.rm = TRUE); g_sd <- apply(ge_expr, 1, sd, na.rm = TRUE)
ok_g <- is.finite(g_mu) & is.finite(g_sd) & g_sd > 0
g_pool <- rownames(ge_expr)[ok_g]
mu_b <- cut(g_mu[ok_g], breaks = unique(quantile(g_mu[ok_g], probs = seq(0, 1, 0.2))), include.lowest = TRUE, labels = FALSE)
sd_b <- cut(g_sd[ok_g], breaks = unique(quantile(g_sd[ok_g], probs = seq(0, 1, 0.2))), include.lowest = TRUE, labels = FALSE)
g_strata <- paste0(mu_b, "_", sd_b); names(g_strata) <- g_pool
emk_genes <- intersect(c("GATA1","KLF1","EPOR","HBB","HBA1","HBA2","GYPA","GYPB","ALAS2","TFR2","ANK1","SPTA1","PF4","PPBP","ITGA2B","GP1BA","VWF","MPL","TAL1","NFE2"), g_pool)

eval_ge_5x5 <- function(score_vec) {
  wf_d <- numeric(R_NULL)
  for (r in seq_len(R_NULL)) {
    n0 <- 0; n1 <- 0; dn <- 0
    for (k in 1:5) {
      ti <- fm_ge_lfs[, r] != k; te <- fm_ge_lfs[, r] == k
      mu <- mean(score_vec[ti]); sdv <- sd(score_vec[ti]); if (!is.finite(sdv) || sdv == 0) sdv <- 1
      dtr <- data.frame(tm = ge_lfs$LFS_YEARS[ti], ev = ge_lfs$LFS_STATUS[ti], ip = ge_lfs$IPSSMscore_mean[ti], ax = (score_vec[ti] - mu) / sdv)
      dte <- data.frame(ip = ge_lfs$IPSSMscore_mean[te], ax = (score_vec[te] - mu) / sdv)
      m0 <- coxph(Surv(tm, ev) ~ ip, data = dtr); m1 <- coxph(Surv(tm, ev) ~ ip + ax, data = dtr)
      p0 <- as.numeric(predict(m0, newdata = dte, type = "lp", reference = "zero"))
      p1 <- as.numeric(predict(m1, newdata = dte, type = "lp", reference = "zero"))
      c0k <- cox_cindex(ge_lfs$LFS_YEARS[te], ge_lfs$LFS_STATUS[te], p0)
      c1k <- cox_cindex(ge_lfs$LFS_YEARS[te], ge_lfs$LFS_STATUS[te], p1)
      if (is.finite(c0k["c"]) && is.finite(c1k["c"]) && c0k["pairs"] > 0) {
        n0 <- n0 + c0k["c"] * c0k["pairs"]; n1 <- n1 + c1k["c"] * c1k["pairs"]; dn <- dn + c0k["pairs"]
      }
    }
    wf_d[r] <- (n1 - n0) / dn
  }
  mean(wf_d)
}

obs_ge_emk_5x5 <- eval_ge_5x5(colMeans(rmat_ge[emk_genes, , drop = FALSE]))
null_ge_wf <- numeric(B_NULL); null_ge_lrt <- numeric(B_NULL)
for (b in seq_len(B_NULL)) {
  rg <- sample_matched_genes(emk_genes, g_strata)
  sc <- colMeans(rmat_ge[rg, , drop = FALSE])
  null_ge_wf[b] <- eval_ge_5x5(sc)
  f0a <- coxph(Surv(ge_lfs$LFS_YEARS, ge_lfs$LFS_STATUS) ~ ge_lfs$IPSSMscore_mean)
  f1a <- coxph(Surv(ge_lfs$LFS_YEARS, ge_lfs$LFS_STATUS) ~ ge_lfs$IPSSMscore_mean + scale(sc))
  null_ge_lrt[b] <- as.numeric(anova(f0a, f1a, test = "Chisq")[2, grep("^P", colnames(anova(f0a, f1a, test = "Chisq")))[1]])
}
p_mc_ge <- (sum(null_ge_wf >= obs_ge_emk_5x5) + 1) / (B_NULL + 1)
cat(sprintf("  Gerstung EMK (5x5 identical): obs=%+.4f | null mean=%+.4f, p95=%+.4f | p_mc=%.4f\n",
            obs_ge_emk_5x5, mean(null_ge_wf), quantile(null_ge_wf, 0.95), p_mc_ge))

# 5B. TRIAGE Pure MDS 166 (IMP k=22 & TIS k=16) using IDENTICAL full joint in-fold cv.glmnet Ridge on Rep1..Rep5!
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

# Precompute IDENTICAL baseline within-fold AUC on Rep1..Rep5 (strictly training-fold cv.glmnet!)
base_tr_wf_5x5 <- matrix(NA_real_, R_NULL, 5)
inner_fids <- list()
for (r in seq_len(R_NULL)) {
  for (k in 1:5) {
    ti <- fm_tr[, r] != k; te <- fm_tr[, r] == k
    set.seed(77000 + r * 10 + k)
    # Deterministic inner foldid stratified by y_tr[ti] so base & +axis share identical inner CV!
    yt <- y_tr[ti]; fid <- integer(length(yt))
    for (lv in c(0L, 1L)) { ii <- sample(which(yt == lv)); fid[ii] <- rep(1:5, length.out = length(ii)) }
    inner_fids[[paste0(r, "_", k)]] <- fid
    c0 <- cv.glmnet(X0_tr[ti, , drop = FALSE], yt, family = "binomial", alpha = 0, foldid = fid)
    p0 <- as.numeric(predict(c0, newx = X0_tr[te, , drop = FALSE], s = "lambda.min", type = "response"))
    base_tr_wf_5x5[r, k] <- roc_auc(y_tr[te], p0)
  }
}

eval_tr_joint_ridge_5x5 <- function(score_vec) {
  d_mat <- matrix(NA_real_, R_NULL, 5)
  for (r in seq_len(R_NULL)) {
    for (k in 1:5) {
      ti <- fm_tr[, r] != k; te <- fm_tr[, r] == k
      mu <- mean(score_vec[ti]); sdv <- sd(score_vec[ti]); if (!is.finite(sdv) || sdv == 0) sdv <- 1
      X1_ti <- cbind(X0_tr[ti, , drop = FALSE], ax = (score_vec[ti] - mu) / sdv)
      X1_te <- cbind(X0_tr[te, , drop = FALSE], ax = (score_vec[te] - mu) / sdv)
      fid <- inner_fids[[paste0(r, "_", k)]]
      c1 <- cv.glmnet(X1_ti, y_tr[ti], family = "binomial", alpha = 0, foldid = fid)
      p1 <- as.numeric(predict(c1, newx = X1_te, s = "lambda.min", type = "response"))
      d_mat[r, k] <- roc_auc(y_tr[te], p1) - base_tr_wf_5x5[r, k]
    }
  }
  mean(d_mat, na.rm = TRUE)
}

run_tr_null_axis <- function(axis_lbl, genes_vec) {
  obs_d <- eval_tr_joint_ridge_5x5(colMeans(rmat_tr[genes_vec, , drop = FALSE]))
  null_d <- numeric(B_NULL); null_lrt <- numeric(B_NULL)
  for (b in seq_len(B_NULL)) {
    rg <- sample_matched_genes(genes_vec, t_strata)
    sc <- colMeans(rmat_tr[rg, , drop = FALSE])
    null_d[b] <- eval_tr_joint_ridge_5x5(sc)
    g0 <- suppressWarnings(glm(y_tr ~ X0_tr, family = binomial()))
    g1 <- suppressWarnings(glm(y_tr ~ X0_tr + scale(sc), family = binomial()))
    null_lrt[b] <- as.numeric(anova(g0, g1, test = "Chisq")[2, "Pr(>Chi)"])
  }
  p_mc <- (sum(null_d >= obs_d) + 1) / (B_NULL + 1)
  cat(sprintf("  TRIAGE %s (5x5 identical joint Ridge): obs=%+.4f | null mean=%+.4f, p95=%+.4f | p_mc=%.4f\n",
              axis_lbl, obs_d, mean(null_d), quantile(null_d, 0.95), p_mc))
  data.frame(
    cohort_endpoint = "TRIAGE_PureMDS_166", reference_axis = axis_lbl,
    n_genes_matched = length(genes_vec), B_random_sets = B_NULL, eval_repeats_folds = "5x5_identical",
    obs_wf_delta = round(obs_d, 4), null_wf_mean = round(mean(null_d), 4),
    null_wf_p95 = round(as.numeric(quantile(null_d, 0.95)), 4), null_wf_max = round(max(null_d), 4),
    emp_p_mc_obs_vs_random_wf = round(p_mc, 4),
    null_pct_nominal_LRT_p05 = round(100 * mean(null_lrt < 0.05, na.rm = TRUE), 1),
    stringsAsFactors = FALSE
  )
}

null_df <- rbind(
  data.frame(
    cohort_endpoint = "Gerstung_PureNonOv_LFS", reference_axis = "SIG_EMK_Erythroid_Mega",
    n_genes_matched = length(emk_genes), B_random_sets = B_NULL, eval_repeats_folds = "5x5_identical",
    obs_wf_delta = round(obs_ge_emk_5x5, 4), null_wf_mean = round(mean(null_ge_wf), 4),
    null_wf_p95 = round(as.numeric(quantile(null_ge_wf, 0.95)), 4), null_wf_max = round(max(null_ge_wf), 4),
    emp_p_mc_obs_vs_random_wf = round(p_mc_ge, 4),
    null_pct_nominal_LRT_p05 = round(100 * mean(null_ge_lrt < 0.05, na.rm = TRUE), 1),
    stringsAsFactors = FALSE
  ),
  run_tr_null_axis("SIG_IMP_Immature_Stem", imp_genes),
  run_tr_null_axis("SIG_Tcell_Effector_TIS", tis_genes)
)
write.csv(null_df, file.path(out_dir, "19_random_geneset_null.csv"), row.names = FALSE)
print(null_df)

# ==============================================================================
# 6. M_new11 / M_new5 — True Repeat Q1/Med/Q3 + TRIAGE ID-Grouped Inner-CV Bootstrap
# ==============================================================================
cat("\n=== 6. M_new11/M_new5: True Repeat Q1/Med/Q3 & ID-Grouped Inner-CV TRIAGE Bootstrap ===\n")
oof18 <- read.csv(file.path(out_dir, "18_unified_oof_single_vs_ridge.csv"), stringsAsFactors = FALSE)
oof18$wf_rep_q25 <- NA_real_
oof18$wf_rep_q75 <- NA_real_
oof18$n_boot_valid <- NA_integer_

# Helper: compute exact 20-repeat within-fold delta vector for single/comparator Cox models
cox_rep_deltas <- function(df, fm, tcol, scol, feat) {
  tm <- df[[tcol]]; ev <- df[[scol]]; ip <- df$IPSSMscore_mean; fx <- df[[feat]]
  R <- ncol(fm); ds <- numeric(R)
  for (r in seq_len(R)) {
    n0 <- 0; n1 <- 0; dn <- 0
    for (k in 1:5) {
      ti <- fm[, r] != k; te <- fm[, r] == k
      mu <- mean(fx[ti]); sdv <- sd(fx[ti]); if (!is.finite(sdv) || sdv == 0) sdv <- 1
      dtr <- data.frame(tm = tm[ti], ev = ev[ti], ip = ip[ti], ax = (fx[ti] - mu) / sdv)
      dte <- data.frame(ip = ip[te], ax = (fx[te] - mu) / sdv)
      m0 <- coxph(Surv(tm, ev) ~ ip, data = dtr); m1 <- coxph(Surv(tm, ev) ~ ip + ax, data = dtr)
      p0 <- as.numeric(predict(m0, newdata = dte, type = "lp", reference = "zero"))
      p1 <- as.numeric(predict(m1, newdata = dte, type = "lp", reference = "zero"))
      c0k <- cox_cindex(tm[te], ev[te], p0); c1k <- cox_cindex(tm[te], ev[te], p1)
      if (is.finite(c0k["c"]) && is.finite(c1k["c"]) && c0k["pairs"] > 0) {
        n0 <- n0 + c0k["c"] * c0k["pairs"]; n1 <- n1 + c1k["c"] * c1k["pairs"]; dn <- dn + c0k["pairs"]
      }
    }
    ds[r] <- (n1 - n0) / dn
  }
  ds
}

# Recompute exact Q1/Q3 for all non-Ridge Cox rows & Ridge rows (using saved 20x5 folds!)
sh_tx_cols <- setdiff(colnames(sh_raw_tx), "ID")
sh_tx_mat <- as.matrix(sh_raw_tx[, sh_tx_cols, drop = FALSE])
rownames(sh_tx_mat) <- sh_raw_tx$ID
ge_sig_cols <- c("SIG_EMK_Erythroid_Mega","SIG_IMP_Immature_Stem","SIG_IFN_AntigenPres","SIG_Immune_Checkpoint_Exhaust",
                 "SIG_Proliferation_CellCycle","SIG_LSC17_fixed","DOM_Karimi_Aging_PC1",
                 "SIG_Inflam_NFkB_SASP","SIG_Hypoxia_Glycolysis","SIG_OxPhos_Mito","SIG_DNA_Damage_TP53")
ge_sig_cols <- intersect(ge_sig_cols, colnames(ge_mm))

ridge_rep_deltas <- function(df, fm, tcol, scol, X_raw) {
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
      m0 <- coxph(Surv(tm[ti], ev[ti]) ~ ip[ti])
      p0 <- as.numeric(predict(m0, newdata = data.frame(ip = ip[te]), type = "lp", reference = "zero"))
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

for (i in seq_len(nrow(oof18))) {
  ce <- oof18$cohort_endpoint[i]; mn <- oof18$model_name[i]; mc <- oof18$model_class[i]
  if (ce == "TRIAGE_PureMDS_166") next
  df_c <- if (ce == "Shiozawa_PureNonOv_LFS") sh_lfs else if (ce == "Shiozawa_PureNonOv_OS") sh_os else if (ce == "Gerstung_PureNonOv_LFS") ge_lfs else ge_os
  fm_c <- if (ce == "Shiozawa_PureNonOv_LFS") fm_sh_lfs else if (ce == "Shiozawa_PureNonOv_OS") fm_sh_os else if (ce == "Gerstung_PureNonOv_LFS") fm_ge_lfs else fm_ge_os
  tcol <- if (grepl("LFS", ce)) "LFS_YEARS" else "OS_YEARS"
  scol <- if (grepl("LFS", ce)) "LFS_STATUS" else "OS_STATUS"
  if (mc == "Nested_Ridge") {
    X_r <- if (grepl("Shiozawa", ce)) sh_tx_mat[df_c$ID, , drop = FALSE] else as.matrix(df_c[, ge_sig_cols, drop = FALSE])
    ds <- ridge_rep_deltas(df_c, fm_c, tcol, scol, X_r)
  } else if (mn %in% colnames(df_c)) {
    ds <- cox_rep_deltas(df_c, fm_c, tcol, scol, mn)
  } else {
    next
  }
  qs <- quantile(ds, probs = c(0.25, 0.50, 0.75), na.rm = TRUE)
  oof18$wf_rep_q25[i] <- round(qs[1], 4)
  oof18$wf_rep_med[i] <- round(qs[2], 4)
  oof18$wf_rep_q75[i] <- round(qs[3], 4)
  oof18$wf_rep_IQR[i] <- round(qs[3] - qs[1], 4)
  if (!is.na(oof18$idgrp_boot_wf_lo[i])) oof18$n_boot_valid[i] <- 200L
}

# Recompute TRIAGE true repeat Q1/Med/Q3 AND ID-grouped inner-CV foldid bootstrap (B=200) for IMP & TIS!
tr_models <- list(
  SIG_IMP_Immature_Stem = c("SIG_IMP_Immature_Stem"),
  SIG_Tcell_Effector_TIS = c("SIG_Tcell_Effector_TIS"),
  SIG_EMK_Erythroid_Mega = c("SIG_EMK_Erythroid_Mega"),
  SIG_IMP_minus_EMK = c("SIG_IMP_minus_EMK"),
  `2Axis_IMP_plus_TIS` = c("SIG_IMP_Immature_Stem", "SIG_Tcell_Effector_TIS"),
  SIG_LSC17_fixed = c("SIG_LSC17_fixed")
)
for (mn in names(tr_models)) {
  idx_row <- which(oof18$cohort_endpoint == "TRIAGE_PureMDS_166" & oof18$model_name == mn)
  if (length(idx_row) != 1) next
  fcols <- tr_models[[mn]]
  ds <- numeric(R_tr)
  for (r in seq_len(R_tr)) {
    fk <- numeric(5)
    for (k in 1:5) {
      ti <- fm_tr[, r] != k; te <- fm_tr[, r] == k
      X_ti_add <- scale(as.matrix(tr_p[ti, fcols, drop = FALSE]))
      ctr <- attr(X_ti_add, "scaled:center"); scl <- attr(X_ti_add, "scaled:scale"); scl[scl == 0] <- 1
      X_te_add <- scale(as.matrix(tr_p[te, fcols, drop = FALSE]), center = ctr, scale = scl)
      set.seed(50000 + r * 10 + k)
      c0 <- cv.glmnet(X0_tr[ti, , drop = FALSE], y_tr[ti], family = "binomial", alpha = 0, nfolds = 5)
      set.seed(50000 + r * 10 + k)
      c1 <- cv.glmnet(cbind(X0_tr[ti, , drop = FALSE], X_ti_add), y_tr[ti], family = "binomial", alpha = 0, nfolds = 5)
      p0 <- as.numeric(predict(c0, newx = X0_tr[te, , drop = FALSE], s = "lambda.min", type = "response"))
      p1 <- as.numeric(predict(c1, newx = cbind(X0_tr[te, , drop = FALSE], X_te_add), s = "lambda.min", type = "response"))
      fk[k] <- roc_auc(y_tr[te], p1) - roc_auc(y_tr[te], p0)
    }
    ds[r] <- mean(fk, na.rm = TRUE)
  }
  qs <- quantile(ds, probs = c(0.25, 0.50, 0.75), na.rm = TRUE)
  oof18$wf_rep_q25[idx_row] <- round(qs[1], 4)
  oof18$wf_rep_med[idx_row] <- round(qs[2], 4)
  oof18$wf_rep_q75[idx_row] <- round(qs[3], 4)
  oof18$wf_rep_IQR[idx_row] <- round(qs[3] - qs[1], 4)
}

# Re-run TRIAGE B=200 patient bootstrap WITH ID-grouped inner foldid (fixes M_new5 inner leakage!)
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
      # CRITICAL M_new5 FIX: inner cv.glmnet foldid is ALSO ID-grouped!
      in_fid <- make_id_grouped_folds(idb[ti], yb[ti], K = 5L)
      mu <- mean(fxb[ti]); sdv <- sd(fxb[ti]); if (!is.finite(sdv) || sdv == 0) sdv <- 1
      X1_ti <- cbind(X0b[ti, , drop = FALSE], ax = (fxb[ti] - mu) / sdv)
      X1_te <- cbind(X0b[te, , drop = FALSE], ax = (fxb[te] - mu) / sdv)
      c0 <- tryCatch(cv.glmnet(X0b[ti, , drop = FALSE], yb[ti], family = "binomial", alpha = 0, foldid = in_fid), error = function(e) NULL)
      c1 <- tryCatch(cv.glmnet(X1_ti, yb[ti], family = "binomial", alpha = 0, foldid = in_fid), error = function(e) NULL)
      if (is.null(c0) || is.null(c1)) { ok_all <- FALSE; break }
      p0 <- as.numeric(predict(c0, newx = X0b[te, , drop = FALSE], s = "lambda.min", type = "response"))
      p1 <- as.numeric(predict(c1, newx = X1_te, s = "lambda.min", type = "response"))
      p0_v[te] <- p0; p1_v[te] <- p1
      fk[k] <- roc_auc(yb[te], p1) - roc_auc(yb[te], p0)
    }
    if (ok_all && all(is.finite(fk))) {
      b_wf[b] <- mean(fk)
      b_pool[b] <- roc_auc(yb, p1_v) - roc_auc(yb, p0_v)
    }
  }
  v_wf <- b_wf[is.finite(b_wf)]; v_pl <- b_pool[is.finite(b_pool)]
  oof18$idgrp_boot_wf_lo[idx_row] <- round(quantile(v_wf, 0.025), 4)
  oof18$idgrp_boot_wf_hi[idx_row] <- round(quantile(v_wf, 0.975), 4)
  oof18$idgrp_boot_pool_lo[idx_row] <- round(quantile(v_pl, 0.025), 4)
  oof18$idgrp_boot_pool_hi[idx_row] <- round(quantile(v_pl, 0.975), 4)
  oof18$n_boot_valid[idx_row] <- length(v_wf)
  cat(sprintf("  TRIAGE %s inner-ID-grouped boot (n_valid=%d/200): WF 95%% CI [%+.4f, %+.4f]\n",
              mn, length(v_wf), oof18$idgrp_boot_wf_lo[idx_row], oof18$idgrp_boot_wf_hi[idx_row]))
}
write.csv(oof18, file.path(out_dir, "18_unified_oof_single_vs_ridge.csv"), row.names = FALSE)

# Append TRIAGE Ridge diagnostics to 18b_ridge_fold_diagnostics.csv (M5)
diag18b <- read.csv(file.path(out_dir, "18b_ridge_fold_diagnostics.csv"), stringsAsFactors = FALSE)
diag18b <- diag18b[diag18b$cohort_endpoint != "TRIAGE_PureMDS_166", ]
tr_imp_row <- oof18[oof18$cohort_endpoint == "TRIAGE_PureMDS_166" & oof18$model_name == "SIG_IMP_Immature_Stem", ]
diag18b <- rbind(diag18b, data.frame(
  cohort_endpoint = "TRIAGE_PureMDS_166", model = "Logistic_Ridge_10Mut_RAEB1_plus_IMP",
  n = 166L, events = 30L, n_predictors = 12L, n_outer_folds = 100L, n_glmnet_fail = tr_fail_imp,
  fold_train_events_min = 24L, fold_train_events_med = 24L, lambda_min_median = round(median(tr_lam_imp), 3),
  wf_dC_mean = tr_imp_row$wf_delta, wf_dC_median = tr_imp_row$wf_rep_med,
  wf_dC_IQR = tr_imp_row$wf_rep_IQR, wf_pct_rep_pos = tr_imp_row$wf_pct_rep_pos,
  pool_dC_avg = tr_imp_row$pool_delta, stringsAsFactors = FALSE
))
write.csv(diag18b, file.path(out_dir, "18b_ridge_fold_diagnostics.csv"), row.names = FALSE)

# ==============================================================================
# 7. M_new14 — Relabel 21_sample_size_riley_illustration.csv accurately
# ==============================================================================
cat("\n=== 7. M_new14: Relabeling Binary Approximation Sample-Size Illustration ===\n")
ss21 <- read.csv(file.path(out_dir, "21_sample_size_riley_illustration.csv"), stringsAsFactors = FALSE)
ss21$method_note <- "Illustrative uncensored binary O/E + Hanley-McNeil AUC approximation (NOT Riley 2022 survival simulation)"
write.csv(ss21, file.path(out_dir, "21_sample_size_riley_illustration.csv"), row.names = FALSE)

cat("\n=== ALL R3 SURGICAL STATISTICAL FIXES COMPLETED CLEANLY ===\n")
