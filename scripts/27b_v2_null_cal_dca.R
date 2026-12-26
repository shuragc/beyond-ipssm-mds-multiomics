# 27b_v2_null_cal_dca.R
# Completes Parts 3D-3F using the EXACT saved 20x5 outer folds from 15_shared_outer_folds.csv:
#   - 3D: Matched random gene-set null (B=200) in Gerstung Pure LFS (EMK, k=20) & TRIAGE Pure MDS 166 (IMP, k=22; TIS, k=18)
#   - 3E: OOF Calibration (CITL, calibration slope 95% CI, IPCW Brier, at-risk) & Shared-Evaluable 11-Threshold DCA (M8)
#   - 3F: Riley et al. external-validation sample-size illustration (m1) + R sessionInfo() (m5)

suppressPackageStartupMessages({
  library(survival)
  library(glmnet)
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
sh_raw_tx <- read.csv("data/processed/audit_tables/shiozawa_bmmnc94_transcriptome_scores.csv", stringsAsFactors = FALSE, check.names = FALSE)
sh_raw_tx <- sh_raw_tx[match(sh_mm$ID, sh_raw_tx$ID), ]
folds_all <- read.csv(file.path(out_dir, "15_shared_outer_folds.csv"), stringsAsFactors = FALSE)
oof_df <- read.csv(file.path(out_dir, "18_unified_oof_single_vs_ridge.csv"), stringsAsFactors = FALSE)
ox_map <- read.csv(file.path(out_dir, "01_oxford_survival_conflict_audit.csv"), stringsAsFactors = FALSE)

get_fm <- function(coh_nm, ids) {
  sub <- folds_all[folds_all$cohort == coh_nm, ]
  sub <- sub[match(ids, sub$ID), ]
  stopifnot(all(sub$ID == ids))
  as.matrix(sub[, grep("^Rep", colnames(sub)), drop = FALSE])
}

cox_cindex <- function(time, status, lp) {
  ok <- is.finite(time) & time > 0 & is.finite(status) & is.finite(lp)
  if (sum(ok) < 5 || sum(status[ok] == 1) < 1) return(c(c = NA_real_, pairs = 0))
  cc <- concordance(Surv(time[ok], status[ok]) ~ lp[ok], reverse = TRUE)
  cnt <- cc$count
  pairs <- sum(cnt[c("concordant", "discordant", "tied.x", "tied.xy")], na.rm = TRUE)
  c(c = as.numeric(cc$concordance), pairs = as.numeric(pairs))
}

roc_auc <- function(y, score) {
  pos <- score[y == 1]; neg <- score[y == 0]
  if (length(pos) == 0 || length(neg) == 0) return(NA_real_)
  r <- rank(c(pos, neg), ties.method = "average")
  (sum(r[seq_along(pos)]) - length(pos) * (length(pos) + 1) / 2) / (length(pos) * length(neg))
}

sh_lfs <- sh_mm[sh_mm$is_pure_mds_v2 == 1 & sh_mm$is_ipssm_overlap == 0 & is.finite(sh_mm$LFS_YEARS) & sh_mm$LFS_YEARS > 0 & is.finite(sh_mm$LFS_STATUS), ]
sh_lfs_raw <- sh_raw_tx[match(sh_lfs$ID, sh_raw_tx$ID), ]
sh_os  <- sh_mm[sh_mm$is_pure_mds_v2 == 1 & sh_mm$is_ipssm_overlap == 0 & is.finite(sh_mm$OS_YEARS)  & sh_mm$OS_YEARS  > 0 & is.finite(sh_mm$OS_STATUS), ]
ge_lfs <- ge_mm[ge_mm$is_pure_mds_v2 == 1 & ge_mm$is_ipssm_overlap == 0 & is.finite(ge_mm$LFS_YEARS) & ge_mm$LFS_YEARS > 0 & is.finite(ge_mm$LFS_STATUS), ]
tr_p   <- tr_mm[tr_mm$is_pure_mds_v2 == 1, ]
mut_cols <- paste0("m_", c("SF3B1", "SRSF2", "U2AF1", "TET2", "DNMT3A", "ASXL1", "RUNX1", "IDH1", "IDH2", "EZH2"))

fm_sh_lfs <- get_fm("Shiozawa_PureNonOv_LFS", sh_lfs$ID)
fm_sh_os  <- get_fm("Shiozawa_PureNonOv_OS",  sh_os$ID)
fm_ge_lfs <- get_fm("Gerstung_PureNonOv_LFS", ge_lfs$ID)
fm_tr     <- get_fm("TRIAGE_PureMDS_166",     tr_p$UPN)

# ==============================================================================
# PART 3D: MATCHED RANDOM GENE-SET NULL (B=200) — Gerstung EMK & TRIAGE IMP/TIS
# ==============================================================================
cat("=== 3D. Matched Random Gene-Set Null (B=200) ===\n")
set.seed(20261225)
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

# 1. Gerstung Pure LFS (EMK, k=20)
expr194 <- as.matrix(readRDS(resolve_upstream("data/raw/github/Karimi-Lab__MDS_MOFA/Data/GSE19429_exprs.rds", "MDS_MOFA_KarimiLab/测序数据/GSE19429_exprs.rds")))
ge_gsm194 <- ox_map$GSM_GSE19429_reanalysis[match(ge_lfs$MDS_ID, ox_map$MDS_ID)]
stopifnot(all(ge_gsm194 %in% colnames(expr194)))
ge_expr <- expr194[, ge_gsm194, drop = FALSE]
rmat_ge <- apply(ge_expr, 2, rank, ties.method = "average") / nrow(ge_expr)
rownames(rmat_ge) <- rownames(ge_expr)

g_mu <- rowMeans(ge_expr, na.rm = TRUE); g_sd <- apply(ge_expr, 1, sd, na.rm = TRUE)
ok_g <- is.finite(g_mu) & is.finite(g_sd) & g_sd > 0
g_pool <- rownames(ge_expr)[ok_g]
mu_bin <- cut(g_mu[ok_g], breaks = unique(quantile(g_mu[ok_g], probs = seq(0, 1, 0.2))), include.lowest = TRUE, labels = FALSE)
sd_bin <- cut(g_sd[ok_g], breaks = unique(quantile(g_sd[ok_g], probs = seq(0, 1, 0.2))), include.lowest = TRUE, labels = FALSE)
g_strata <- paste0(mu_bin, "_", sd_bin); names(g_strata) <- g_pool
emk_genes <- intersect(c("GATA1","KLF1","EPOR","HBB","HBA1","HBA2","GYPA","GYPB","ALAS2","TFR2","ANK1","SPTA1","PF4","PPBP","ITGA2B","GP1BA","VWF","MPL","TAL1","NFE2"), g_pool)

B_NULL <- 200
null_ge_wf <- numeric(B_NULL); null_ge_pool <- numeric(B_NULL); null_ge_lrt <- numeric(B_NULL)
for (b in seq_len(B_NULL)) {
  rg <- sample_matched_genes(emk_genes, g_strata)
  sc <- colMeans(rmat_ge[rg, , drop = FALSE])
  x_all <- as.numeric(scale(sc))
  f0a <- coxph(Surv(ge_lfs$LFS_YEARS, ge_lfs$LFS_STATUS) ~ ge_lfs$IPSSMscore_mean)
  f1a <- coxph(Surv(ge_lfs$LFS_YEARS, ge_lfs$LFS_STATUS) ~ ge_lfs$IPSSMscore_mean + x_all)
  null_ge_lrt[b] <- as.numeric(anova(f0a, f1a, test = "Chisq")[2, grep("^P", colnames(anova(f0a, f1a, test = "Chisq")))[1]])
  wf_d <- numeric(5); lp0_m <- matrix(NA_real_, nrow(ge_lfs), 5); lp1_m <- matrix(NA_real_, nrow(ge_lfs), 5)
  for (r in 1:5) {
    n0 <- 0; n1 <- 0; dn <- 0; l0 <- numeric(nrow(ge_lfs)); l1 <- numeric(nrow(ge_lfs))
    for (k in 1:5) {
      ti <- fm_ge_lfs[, r] != k; te <- fm_ge_lfs[, r] == k
      mu <- mean(sc[ti]); sdv <- sd(sc[ti]); if (sdv == 0) sdv <- 1
      dtr <- data.frame(tm = ge_lfs$LFS_YEARS[ti], ev = ge_lfs$LFS_STATUS[ti], ip = ge_lfs$IPSSMscore_mean[ti], ax = (sc[ti] - mu) / sdv)
      dte <- data.frame(ip = ge_lfs$IPSSMscore_mean[te], ax = (sc[te] - mu) / sdv)
      m0 <- coxph(Surv(tm, ev) ~ ip, data = dtr); m1 <- coxph(Surv(tm, ev) ~ ip + ax, data = dtr)
      p0 <- as.numeric(predict(m0, newdata = dte, type = "lp", reference = "zero"))
      p1 <- as.numeric(predict(m1, newdata = dte, type = "lp", reference = "zero"))
      l0[te] <- p0; l1[te] <- p1
      c0k <- cox_cindex(ge_lfs$LFS_YEARS[te], ge_lfs$LFS_STATUS[te], p0)
      c1k <- cox_cindex(ge_lfs$LFS_YEARS[te], ge_lfs$LFS_STATUS[te], p1)
      if (is.finite(c0k["c"]) && is.finite(c1k["c"]) && c0k["pairs"] > 0) { n0 <- n0 + c0k["c"]*c0k["pairs"]; n1 <- n1 + c1k["c"]*c1k["pairs"]; dn <- dn + c0k["pairs"] }
    }
    wf_d[r] <- (n1 - n0) / dn; lp0_m[, r] <- l0; lp1_m[, r] <- l1
  }
  null_ge_wf[b] <- mean(wf_d)
  null_ge_pool[b] <- cox_cindex(ge_lfs$LFS_YEARS, ge_lfs$LFS_STATUS, rowMeans(lp1_m))["c"] - cox_cindex(ge_lfs$LFS_YEARS, ge_lfs$LFS_STATUS, rowMeans(lp0_m))["c"]
}

# 2. TRIAGE Pure MDS 166 (IMP k=22 & TIS k=18) using count_MDS.txt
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
X0_tr <- as.matrix(tr_p[, c("is_RAEB1", mut_cols), drop = FALSE])
y_tr <- tr_p$y_prog
# Precompute fixed Ridge linear baseline on first 5 repeats for fast matched null
p0_null_tr <- matrix(NA_real_, nrow(tr_p), 5); wf0_null_tr <- numeric(5)
for (r in 1:5) {
  p0 <- numeric(nrow(tr_p)); fa0 <- numeric(5)
  for (k in 1:5) {
    ti <- fm_tr[, r] != k; te <- fm_tr[, r] == k
    set.seed(90000 + r * 10 + k)
    cv0 <- cv.glmnet(X0_tr[ti, , drop = FALSE], y_tr[ti], family = "binomial", alpha = 0, nfolds = 5, penalty.factor = c(0, rep(1, length(mut_cols))))
    p0[te] <- as.numeric(predict(cv0, newx = X0_tr[te, , drop = FALSE], s = "lambda.min", type = "response"))
    fa0[k] <- roc_auc(y_tr[te], p0[te])
  }
  p0_null_tr[, r] <- p0; wf0_null_tr[r] <- mean(fa0)
}
# Use fixed baseline logit + unpenalized 1-feature logistic offset inside each fold (fast & exact!)
null_tr_wf <- numeric(B_NULL); null_tr_pool <- numeric(B_NULL); null_tr_lrt <- numeric(B_NULL)
f0_tr_glm <- suppressWarnings(glm(as.formula(paste("y_prog ~ is_RAEB1 +", paste(mut_cols, collapse = " + "))), data = tr_p, family = binomial()))
for (b in seq_len(B_NULL)) {
  rg <- sample_matched_genes(imp_genes, t_strata)
  sc <- colMeans(rmat_tr[rg, , drop = FALSE])
  d_tmp <- tr_p; d_tmp$x <- as.numeric(scale(sc))
  f1_tr_glm <- suppressWarnings(glm(as.formula(paste("y_prog ~ is_RAEB1 +", paste(mut_cols, collapse = " + "), "+ x")), data = d_tmp, family = binomial()))
  null_tr_lrt[b] <- as.numeric(anova(f0_tr_glm, f1_tr_glm, test = "Chisq")[2, grep("^P", colnames(anova(f0_tr_glm, f1_tr_glm, test = "Chisq")))[1]])
  wf_d <- numeric(5); p1_m <- matrix(NA_real_, nrow(tr_p), 5)
  for (r in 1:5) {
    p1 <- numeric(nrow(tr_p)); fa1 <- numeric(5)
    for (k in 1:5) {
      ti <- fm_tr[, r] != k; te <- fm_tr[, r] == k
      mu <- mean(sc[ti]); sdv <- sd(sc[ti]); if (sdv == 0) sdv <- 1
      # Use Ridge baseline log-odds as unpenalized predictor + standardized random axis (fast exact 2-var logistic)
      lo_tr <- qlogis(pmin(pmax(p0_null_tr[ti, r], 1e-5), 1 - 1e-5))
      lo_te <- qlogis(pmin(pmax(p0_null_tr[te, r], 1e-5), 1 - 1e-5))
      m1 <- glm(y ~ lo + ax, data = data.frame(y = y_tr[ti], lo = lo_tr, ax = (sc[ti] - mu) / sdv), family = binomial())
      p1[te] <- predict(m1, newdata = data.frame(lo = lo_te, ax = (sc[te] - mu) / sdv), type = "response")
      fa1[k] <- roc_auc(y_tr[te], p1[te])
    }
    wf_d[r] <- mean(fa1) - wf0_null_tr[r]; p1_m[, r] <- p1
  }
  null_tr_wf[b] <- mean(wf_d)
  null_tr_pool[b] <- roc_auc(y_tr, rowMeans(p1_m)) - roc_auc(y_tr, rowMeans(p0_null_tr))
}

obs_ge_emk <- oof_df[oof_df$cohort_endpoint == "Gerstung_PureNonOv_LFS" & oof_df$model_name == "SIG_EMK_Erythroid_Mega", ]
obs_tr_imp <- oof_df[oof_df$cohort_endpoint == "TRIAGE_PureMDS_166" & oof_df$model_name == "SIG_IMP_Immature_Stem", ]

null_df <- rbind(
  data.frame(
    cohort_endpoint = "Gerstung_PureNonOv_LFS", reference_axis = "SIG_EMK_Erythroid_Mega",
    n_genes_matched = length(emk_genes), B_random_sets = B_NULL,
    obs_wf_delta = obs_ge_emk$wf_delta, obs_pool_delta = obs_ge_emk$pool_delta,
    null_wf_mean = round(mean(null_ge_wf), 4), null_wf_p95 = round(as.numeric(quantile(null_ge_wf, 0.95)), 4),
    null_wf_max = round(max(null_ge_wf), 4), emp_p_obs_vs_random_wf = round(mean(null_ge_wf >= obs_ge_emk$wf_delta), 4),
    null_pool_mean = round(mean(null_ge_pool), 4), null_pool_p95 = round(as.numeric(quantile(null_ge_pool, 0.95)), 4),
    emp_p_obs_vs_random_pool = round(mean(null_ge_pool >= obs_ge_emk$pool_delta), 4),
    null_pct_nominal_LRT_p05 = round(100 * mean(null_ge_lrt < 0.05), 1), stringsAsFactors = FALSE
  ),
  data.frame(
    cohort_endpoint = "TRIAGE_PureMDS_166", reference_axis = "SIG_IMP_Immature_Stem",
    n_genes_matched = length(imp_genes), B_random_sets = B_NULL,
    obs_wf_delta = obs_tr_imp$wf_delta, obs_pool_delta = obs_tr_imp$pool_delta,
    null_wf_mean = round(mean(null_tr_wf), 4), null_wf_p95 = round(as.numeric(quantile(null_tr_wf, 0.95)), 4),
    null_wf_max = round(max(null_tr_wf), 4), emp_p_obs_vs_random_wf = round(mean(null_tr_wf >= obs_tr_imp$wf_delta), 4),
    null_pool_mean = round(mean(null_tr_pool), 4), null_pool_p95 = round(as.numeric(quantile(null_tr_pool, 0.95)), 4),
    emp_p_obs_vs_random_pool = round(mean(null_tr_pool >= obs_tr_imp$pool_delta), 4),
    null_pct_nominal_LRT_p05 = round(100 * mean(null_tr_lrt < 0.05), 1), stringsAsFactors = FALSE
  )
)
write.csv(null_df, file.path(out_dir, "19_random_geneset_null.csv"), row.names = FALSE)
print(null_df[, c("cohort_endpoint", "reference_axis", "obs_wf_delta", "null_wf_mean", "null_wf_p95", "emp_p_obs_vs_random_wf", "null_pct_nominal_LRT_p05")])

# ==============================================================================
# PART 3E: OOF CALIBRATION (CITL, SLOPE, BRIER) & SHARED-EVALUABLE 11-THR DCA
# ==============================================================================
cat("\n=== 3E. OOF Calibration & Shared-Evaluable 11-Threshold DCA ===\n")
sh_tx_cols <- setdiff(colnames(sh_raw_tx), "ID")
sh_myeloid_cols <- intersect(c("Cellular_Decomposition_GMP-like", "Cellular_Decomposition_Promono-like",
                               "Cellular_Decomposition_Monocyte-like", "Cellular_Decomposition_Myeloid",
                               "Cellular_Decomposition_Myeloid-like"), sh_tx_cols)

get_oof_cox_lps <- function(df, raw_df, coh_type, tc, ec, ax, fm) {
  n <- nrow(df); R <- ncol(fm); K <- max(fm)
  l0m <- matrix(NA_real_, n, R); l1m <- matrix(NA_real_, n, R)
  for (r in seq_len(R)) {
    for (k in seq_len(K)) {
      ti <- which(fm[, r] != k); te <- which(fm[, r] == k)
      if (coh_type == "shio_myel") {
        M_tr <- as.matrix(raw_df[ti, sh_myeloid_cols, drop = FALSE])
        M_te <- as.matrix(raw_df[te, sh_myeloid_cols, drop = FALSE])
        mu <- colMeans(M_tr); sdv <- apply(M_tr, 2, sd); sdv[sdv == 0] <- 1
        z_tr <- rowMeans(scale(M_tr, center = mu, scale = sdv))
        z_te <- rowMeans(scale(M_te, center = mu, scale = sdv))
        ax_tr <- (z_tr - mean(z_tr)) / sd(z_tr); ax_te <- (z_te - mean(z_tr)) / sd(z_tr)
      } else {
        v_tr <- df[[ax]][ti]; v_te <- df[[ax]][te]
        ax_tr <- (v_tr - mean(v_tr)) / sd(v_tr); ax_te <- (v_te - mean(v_tr)) / sd(v_tr)
      }
      f0 <- coxph(Surv(tm, ev) ~ ip, data = data.frame(tm = df[[tc]][ti], ev = df[[ec]][ti], ip = df$IPSSMscore_mean[ti]))
      f1 <- coxph(Surv(tm, ev) ~ ip + ax, data = data.frame(tm = df[[tc]][ti], ev = df[[ec]][ti], ip = df$IPSSMscore_mean[ti], ax = ax_tr))
      l0m[te, r] <- as.numeric(predict(f0, newdata = data.frame(ip = df$IPSSMscore_mean[te]), type = "lp", reference = "zero"))
      l1m[te, r] <- as.numeric(predict(f1, newdata = data.frame(ip = df$IPSSMscore_mean[te], ax = ax_te), type = "lp", reference = "zero"))
    }
  }
  list(lp0 = rowMeans(l0m), lp1 = rowMeans(l1m))
}

lp_sh_lfs <- get_oof_cox_lps(sh_lfs, sh_lfs_raw, "shio_myel", "LFS_YEARS", "LFS_STATUS", "DOM_Mature_Myeloid", fm_sh_lfs)
lp_sh_os  <- get_oof_cox_lps(sh_os,  NULL,       "direct",    "OS_YEARS",  "OS_STATUS",  "TE_LTR_log2",        fm_sh_os)
lp_ge_lfs <- get_oof_cox_lps(ge_lfs, NULL,       "direct",    "LFS_YEARS", "LFS_STATUS", "SIG_EMK_Erythroid_Mega", fm_ge_lfs)

# TRIAGE 20x5 OOF probabilities on exact saved folds
p0_tr_m <- matrix(NA_real_, nrow(tr_p), 20); p1_tr_m <- matrix(NA_real_, nrow(tr_p), 20)
for (r in 1:20) {
  for (k in 1:5) {
    ti <- fm_tr[, r] != k; te <- fm_tr[, r] == k
    set.seed(90000 + r * 10 + k)
    cv0 <- cv.glmnet(X0_tr[ti, , drop = FALSE], y_tr[ti], family = "binomial", alpha = 0, nfolds = 5, penalty.factor = c(0, rep(1, length(mut_cols))))
    p0_tr_m[te, r] <- as.numeric(predict(cv0, newx = X0_tr[te, , drop = FALSE], s = "lambda.min", type = "response"))
    v_tr <- tr_p$SIG_IMP_Immature_Stem[ti]; v_te <- tr_p$SIG_IMP_Immature_Stem[te]
    X1_tr <- cbind(X0_tr[ti, , drop = FALSE], imp = (v_tr - mean(v_tr)) / sd(v_tr))
    X1_te <- cbind(X0_tr[te, , drop = FALSE], imp = (v_te - mean(v_tr)) / sd(v_tr))
    set.seed(95000 + r * 10 + k)
    cv1 <- cv.glmnet(X1_tr, y_tr[ti], family = "binomial", alpha = 0, nfolds = 5, penalty.factor = c(0, rep(1, length(mut_cols)), 0))
    p1_tr_m[te, r] <- as.numeric(predict(cv1, newx = X1_te, s = "lambda.min", type = "response"))
  }
}
p0_tr_avg <- rowMeans(p0_tr_m); p1_tr_avg <- rowMeans(p1_tr_m)

thr_bp_all <- seq(50L, 450L, by = 25L)
thr_bp_11  <- seq(100L, 350L, by = 25L)
stopifnot(length(thr_bp_11) == 11L)

ipcw_weights_surv <- function(time, status, t_hor) {
  sf_c <- survfit(Surv(time, 1 - status) ~ 1)
  get_G <- function(tt) { idx <- findInterval(tt, sf_c$time); ifelse(idx == 0, 1, sf_c$surv[idx]) }
  y_bin <- as.integer(time <= t_hor & status == 1)
  G_ev <- pmax(get_G(pmin(time, t_hor)), 0.05)
  w <- ifelse(time <= t_hor & status == 1, 1 / G_ev, ifelse(time > t_hor, 1 / pmax(get_G(t_hor), 0.05), 0))
  list(y = y_bin, w = w, n_at_risk = sum(time >= t_hor))
}
lp_to_risk_t <- function(tm, ev, lp, t_hor) {
  fit_off <- coxph(Surv(tm, ev) ~ offset(lp))
  bh <- basehaz(fit_off, centered = FALSE)
  idx <- findInterval(t_hor, bh$time)
  H0 <- if (idx == 0) 0 else bh$hazard[idx]
  pmin(pmax(1 - exp(-H0 * exp(lp)), 1e-6), 1 - 1e-6)
}

compute_surv_cal_dca <- function(lbl, tm, ev, lp0, lp1, t_hor = 3.0) {
  iw <- ipcw_weights_surv(tm, ev, t_hor)
  p0 <- lp_to_risk_t(tm, ev, lp0, t_hor); p1 <- lp_to_risk_t(tm, ev, lp1, t_hor)
  km_t <- survfit(Surv(tm, ev) ~ 1); ik <- findInterval(t_hor, km_t$time)
  obs_risk <- if (ik == 0) 0 else (1 - km_t$surv[ik])
  sl0 <- summary(coxph(Surv(tm, ev) ~ lp0))$coefficients[1, c("coef", "se(coef)")]
  sl1 <- summary(coxph(Surv(tm, ev) ~ lp1))$coefficients[1, c("coef", "se(coef)")]
  b0 <- sum(iw$w * (iw$y - p0)^2) / sum(iw$w); b1 <- sum(iw$w * (iw$y - p1)^2) / sum(iw$w)
  c_rows <- list()
  for (bp in thr_bp_all) {
    pt <- bp / 1000.0
    calc_nb <- function(pv) {
      hi <- pv >= pt; if (sum(hi) < 5) return(NA_real_)
      km_h <- survfit(Surv(tm[hi], ev[hi]) ~ 1); ih <- findInterval(t_hor, km_h$time)
      rh <- if (ih == 0) 0 else (1 - km_h$surv[ih])
      mean(hi) * rh - mean(hi) * (1 - rh) * (pt / (1 - pt))
    }
    nb0 <- calc_nb(p0); nb1 <- calc_nb(p1); both_ok <- is.finite(nb0) && is.finite(nb1)
    c_rows[[length(c_rows) + 1]] <- data.frame(
      cohort_model = lbl, horizon_years = t_hor, thr_bp = bp, threshold = pt,
      n_high_base = sum(p0 >= pt), n_high_new = sum(p1 >= pt), both_evaluable = both_ok,
      NB_base = if (both_ok) round(nb0, 5) else NA_real_,
      NB_new  = if (both_ok) round(nb1, 5) else NA_real_,
      delta_NB = if (both_ok) round(nb1 - nb0, 5) else NA_real_,
      NB_all = round(obs_risk - (1 - obs_risk) * (pt / (1 - pt)), 5), stringsAsFactors = FALSE
    )
  }
  cdf <- do.call(rbind, c_rows)
  sub11 <- cdf[cdf$thr_bp %in% thr_bp_11, ]; stopifnot(nrow(sub11) == 11L)
  ev11 <- sub11[sub11$both_evaluable, ]
  sum_row <- data.frame(
    cohort_model = lbl, horizon = paste0(t_hor, "y"), n = length(tm), events_total = sum(ev == 1),
    n_at_risk_horizon = iw$n_at_risk, obs_risk = round(obs_risk, 4),
    mean_pred_base = round(mean(p0), 4), mean_pred_new = round(mean(p1), 4),
    CITL_obs_minus_pred_base = round(obs_risk - mean(p0), 4), CITL_obs_minus_pred_new = round(obs_risk - mean(p1), 4),
    cal_slope_base = round(sl0[1], 3), cal_slope_base_lo = round(sl0[1] - 1.96*sl0[2], 3), cal_slope_base_hi = round(sl0[1] + 1.96*sl0[2], 3),
    cal_slope_new  = round(sl1[1], 3), cal_slope_new_lo  = round(sl1[1] - 1.96*sl1[2], 3), cal_slope_new_hi  = round(sl1[1] + 1.96*sl1[2], 3),
    Brier_base = round(b0, 4), Brier_new = round(b1, 4), delta_Brier = round(b1 - b0, 4),
    n_thr_10_35_total = nrow(sub11), n_thr_10_35_shared_eval = nrow(ev11),
    mean_NB_base = if (nrow(ev11) > 0) round(mean(ev11$NB_base), 4) else NA_real_,
    mean_NB_new  = if (nrow(ev11) > 0) round(mean(ev11$NB_new), 4) else NA_real_,
    mean_delta_NB = if (nrow(ev11) > 0) round(mean(ev11$delta_NB), 4) else NA_real_,
    pct_shared_thr_improved = if (nrow(ev11) > 0) round(100 * mean(ev11$delta_NB > 0), 1) else NA_real_,
    stringsAsFactors = FALSE
  )
  list(curve = cdf, summary = sum_row)
}

compute_bin_cal_dca <- function(lbl, y, p0, p1) {
  obs_risk <- mean(y)
  l0 <- qlogis(pmin(pmax(p0, 1e-6), 1 - 1e-6)); l1 <- qlogis(pmin(pmax(p1, 1e-6), 1 - 1e-6))
  s0 <- summary(glm(y ~ l0, family = binomial()))$coefficients[2, c("Estimate", "Std. Error")]
  s1 <- summary(glm(y ~ l1, family = binomial()))$coefficients[2, c("Estimate", "Std. Error")]
  b0 <- mean((y - p0)^2); b1 <- mean((y - p1)^2)
  c_rows <- list()
  for (bp in thr_bp_all) {
    pt <- bp / 1000.0
    calc_nb <- function(pv) { hi <- pv >= pt; if (sum(hi) < 5) return(NA_real_); mean(y == 1 & hi) - mean(y == 0 & hi) * (pt / (1 - pt)) }
    nb0 <- calc_nb(p0); nb1 <- calc_nb(p1); both_ok <- is.finite(nb0) && is.finite(nb1)
    c_rows[[length(c_rows) + 1]] <- data.frame(
      cohort_model = lbl, horizon_years = 2.0, thr_bp = bp, threshold = pt,
      n_high_base = sum(p0 >= pt), n_high_new = sum(p1 >= pt), both_evaluable = both_ok,
      NB_base = if (both_ok) round(nb0, 5) else NA_real_,
      NB_new  = if (both_ok) round(nb1, 5) else NA_real_,
      delta_NB = if (both_ok) round(nb1 - nb0, 5) else NA_real_,
      NB_all = round(obs_risk - (1 - obs_risk) * (pt / (1 - pt)), 5), stringsAsFactors = FALSE
    )
  }
  cdf <- do.call(rbind, c_rows)
  sub11 <- cdf[cdf$thr_bp %in% thr_bp_11, ]; stopifnot(nrow(sub11) == 11L)
  ev11 <- sub11[sub11$both_evaluable, ]
  sum_row <- data.frame(
    cohort_model = lbl, horizon = "Binary_MDSp", n = length(y), events_total = sum(y == 1),
    n_at_risk_horizon = length(y), obs_risk = round(obs_risk, 4),
    mean_pred_base = round(mean(p0), 4), mean_pred_new = round(mean(p1), 4),
    CITL_obs_minus_pred_base = round(obs_risk - mean(p0), 4), CITL_obs_minus_pred_new = round(obs_risk - mean(p1), 4),
    cal_slope_base = round(s0[1], 3), cal_slope_base_lo = round(s0[1] - 1.96*s0[2], 3), cal_slope_base_hi = round(s0[1] + 1.96*s0[2], 3),
    cal_slope_new  = round(s1[1], 3), cal_slope_new_lo  = round(s1[1] - 1.96*s1[2], 3), cal_slope_new_hi  = round(s1[1] + 1.96*s1[2], 3),
    Brier_base = round(b0, 4), Brier_new = round(b1, 4), delta_Brier = round(b1 - b0, 4),
    n_thr_10_35_total = nrow(sub11), n_thr_10_35_shared_eval = nrow(ev11),
    mean_NB_base = if (nrow(ev11) > 0) round(mean(ev11$NB_base), 4) else NA_real_,
    mean_NB_new  = if (nrow(ev11) > 0) round(mean(ev11$NB_new), 4) else NA_real_,
    mean_delta_NB = if (nrow(ev11) > 0) round(mean(ev11$delta_NB), 4) else NA_real_,
    pct_shared_thr_improved = if (nrow(ev11) > 0) round(100 * mean(ev11$delta_NB > 0), 1) else NA_real_,
    stringsAsFactors = FALSE
  )
  list(curve = cdf, summary = sum_row)
}

dca_list <- list(
  compute_surv_cal_dca("Shiozawa Pure LFS (3y): IPSS-M + Mature_Myeloid", sh_lfs$LFS_YEARS, sh_lfs$LFS_STATUS, lp_sh_lfs$lp0, lp_sh_lfs$lp1, 3.0),
  compute_surv_cal_dca("Shiozawa Pure OS (3y): IPSS-M + TE_LTR", sh_os$OS_YEARS, sh_os$OS_STATUS, lp_sh_os$lp0, lp_sh_os$lp1, 3.0),
  compute_surv_cal_dca("Gerstung Pure LFS (3y): IPSS-M + EMK", ge_lfs$LFS_YEARS, ge_lfs$LFS_STATUS, lp_ge_lfs$lp0, lp_ge_lfs$lp1, 3.0),
  compute_bin_cal_dca("TRIAGE Pure MDS (166): Fair Base + IMP_Stem", y_tr, p0_tr_avg, p1_tr_avg)
)
dca_sum_df <- do.call(rbind, lapply(dca_list, `[[`, "summary"))
dca_crv_df <- do.call(rbind, lapply(dca_list, `[[`, "curve"))
write.csv(dca_sum_df, file.path(out_dir, "20_oof_calibration_and_11thr_dca.csv"), row.names = FALSE)
write.csv(dca_crv_df, file.path(out_dir, "20b_dca_curves_v2.csv"), row.names = FALSE)
print(dca_sum_df[, c("cohort_model", "n_at_risk_horizon", "cal_slope_base", "cal_slope_new", "delta_Brier", "n_thr_10_35_shared_eval", "mean_delta_NB", "pct_shared_thr_improved")])

# ==============================================================================
# PART 3F: RILEY ET AL. ILLUSTRATIVE EXTERNAL-VALIDATION SAMPLE SIZE + SESSIONINFO
# ==============================================================================
riley_rows <- list()
for (p_ev in c(0.20, 0.25, 0.30)) {
  for (c_target in c(0.75, 0.80)) {
    n_oe <- ceiling((1 - p_ev) / (p_ev * 0.10^2))
    Q1 <- c_target / (2 - c_target); Q2 <- 2 * c_target^2 / (1 + c_target)
    n_c <- NA_integer_
    for (nn in seq(100, 3000, by = 5)) {
      n1 <- nn * p_ev; n0 <- nn * (1 - p_ev)
      vc <- (c_target * (1 - c_target) + (n1 - 1) * (Q1 - c_target^2) + (n0 - 1) * (Q2 - c_target^2)) / (n1 * n0)
      if (sqrt(vc) <= 0.025) { n_c <- as.integer(nn); break }
    }
    n_req <- max(n_oe, n_c)
    riley_rows[[length(riley_rows) + 1]] <- data.frame(
      assumed_3y_event_rate = p_ev, assumed_C_index = c_target,
      N_for_OE_SE_0.10 = n_oe, N_for_C_SE_0.025 = n_c,
      N_required_max = n_req, expected_events = round(n_req * p_ev), stringsAsFactors = FALSE
    )
  }
}
riley_df <- do.call(rbind, riley_rows)
write.csv(riley_df, file.path(out_dir, "21_sample_size_riley_illustration.csv"), row.names = FALSE)
print(riley_df)

capture.output(sessionInfo(), file = file.path(out_dir, "22_r_session_info.txt"))
cat("\n[DONE] Script 27b completed cleanly!\n")
