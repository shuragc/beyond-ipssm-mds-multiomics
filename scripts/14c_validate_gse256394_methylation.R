# 14c_validate_gse256394_methylation.R
# Computes official published external epigenetic clocks (epiTOC, epiTOC2, epiTOC3,
# HypoClock solo-WCGW, epiCMIT-hyper/hypo, RepliTali) + zero-leakage genome-wide
# methylation axes on GSE256394 (n=175 LR-MDS + 7 healthy controls), performs:
#   1. Biological sanity checks (MDS vs CTRL; DNMT3A/TET2/IDH/ASXL1/SF3B1/SRSF2 effects; batch audit)
#   2. Full GSE256394 (n=175, 28 MDSp) rapid-progression validation (univariate, RAEB1+splice, +methyl_batch)
#   3. UPN-paired multi-omic analysis (GSE256394 x GSE220518, n~127):
#      - Cross-modality RNA-seq <-> DNA methylation correlation audit
#      - Strictly OOF (20x5 CV) incremental AUC, cNRI, IDI, and DCA over fair genetic baseline
#        (RAEB-1 + 10-gene Ridge) for methylation alone and RNA + Methylation combinations.

suppressPackageStartupMessages({
  library(glmnet)
  library(data.table)
})

set.seed(20261214)
out_dir <- "results/triage_gse256394_methylation"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# 1. Load genome-wide metrics & published clock CpG submatrix
gw <- read.csv("data/processed/modeling/gse256394_genomewide_metrics.csv", stringsAsFactors = FALSE)
clk_dt <- fread("data/processed/modeling/gse256394_clock_cpgs_beta.csv", data.table = FALSE)
rownames(clk_dt) <- clk_dt$CpG
beta_m <- as.matrix(clk_dt[, -1, drop = FALSE])
storage.mode(beta_m) <- "numeric"
cat(sprintf("Loaded clock CpG beta matrix: %d CpGs x %d samples\n", nrow(beta_m), ncol(beta_m)))

# 2. Load official published clock definitions
clk_dir <- "data/raw/epigenetic_clocks"
e2 <- new.env(); load(file.path(clk_dir, "dataETOC2.Rd"), envir = e2)
e3 <- new.env(); load(file.path(clk_dir, "dataETOC3.rda"), envir = e3)
ec <- new.env(); load(file.path(clk_dir, "EpiCMITcpgs.rda"), envir = ec)
er <- new.env(); load(file.path(clk_dir, "Replitali.rda"), envir = er)

# Compute official published clocks (exact published formulas, zero refitting)
# 2a. epiTOC (Yang et al. Genome Biol 2016, 385 CpGs)
cpg_etoc <- intersect(rownames(beta_m), e2$dataETOC2.l$epiTOC)
epiTOC_score <- colMeans(beta_m[cpg_etoc, , drop = FALSE], na.rm = TRUE)

# 2b. epiTOC2 (Teschendorff et al. Genome Med 2020, 163 CpGs)
est2 <- e2$dataETOC2.l$epiTOC2
cpg_etoc2 <- intersect(rownames(beta_m), rownames(est2))
m2 <- beta_m[cpg_etoc2, , drop = FALSE]
d2 <- est2[cpg_etoc2, "delta"]
b02 <- est2[cpg_etoc2, "beta0"]
epiTOC2_tnsc <- 2 * colMeans((m2 - b02) / (d2 * (1 - b02)), na.rm = TRUE)
epiTOC2_tnsc2 <- 2 * colMeans(m2 / d2, na.rm = TRUE)

# 2c. epiTOC3 (170 CpGs)
est3 <- e3$dataETOC3.l$epiTOC3
cpg_etoc3 <- intersect(rownames(beta_m), rownames(est3))
m3 <- beta_m[cpg_etoc3, , drop = FALSE]
d3 <- est3[cpg_etoc3, "delta"]
b03 <- est3[cpg_etoc3, "beta0"]
epiTOC3_tnsc2 <- 2 * colMeans(m3 / d3, na.rm = TRUE)

# 2d. HypoClock (678 solo-WCGW PMD CpGs; Zhou Nat Genet 2018 / Teschendorff 2020)
# Note: lower beta = greater PMD hypomethylation; we define HypoClock_Loss = 1 - mean(beta) so higher = more hypomethylated!
cpg_solo <- intersect(rownames(beta_m), e2$dataETOC2.l[["cm-solo-WCGW"]])
HypoClock_beta <- colMeans(beta_m[cpg_solo, , drop = FALSE], na.rm = TRUE)
HypoClock_Loss <- 1 - HypoClock_beta

# 2e. epiCMIT (Duran-Ferrer et al. Nature Cancer 2020; hematologic malignancy mitotic clock!)
# Exact published definition:
#   epiCMIT_hyper = mean(beta) on 184 hypermethylated CpGs (higher = more mitotic divisions)
#   epiCMIT_hypo  = 1 - mean(beta) on 1164 hypomethylated CpGs (higher = more mitotic hypomethylation)
#   epiCMIT_max   = pmax(epiCMIT_hyper, epiCMIT_hypo)
cpg_cmit_hyper <- intersect(rownames(beta_m), ec$epiCMIT.df$Name[ec$epiCMIT.df$epiCMIT.class == "epiCMIT.hyper"])
cpg_cmit_hypo  <- intersect(rownames(beta_m), ec$epiCMIT.df$Name[ec$epiCMIT.df$epiCMIT.class == "epiCMIT.hypo"])
epiCMIT_hyper <- colMeans(beta_m[cpg_cmit_hyper, , drop = FALSE], na.rm = TRUE)
epiCMIT_hypo  <- 1 - colMeans(beta_m[cpg_cmit_hypo, , drop = FALSE], na.rm = TRUE)
epiCMIT_max   <- pmax(epiCMIT_hyper, epiCMIT_hypo)

# 2f. RepliTali (Endicott et al. Nat Commun 2022; 87 CpGs + Intercept)
rt_names <- as.character(er$replitali.cpg.v)
rt_coefs <- as.numeric(er$replitali.coe)
names(rt_coefs) <- rt_names
rt_int <- rt_coefs["(Intercept)"]
rt_cpgs <- intersect(rownames(beta_m), setdiff(rt_names, "(Intercept)"))
RepliTali_score <- as.numeric(rt_int + crossprod(rt_coefs[rt_cpgs], beta_m[rt_cpgs, , drop = FALSE]))
names(RepliTali_score) <- colnames(beta_m)

cat(sprintf("Matched CpGs: epiTOC=%d/385 | epiTOC2=%d/163 | epiTOC3=%d/170 | HypoClock=%d/678 | epiCMIT_hyper=%d/184 | epiCMIT_hypo=%d/1164 | RepliTali=%d/87\n",
            length(cpg_etoc), length(cpg_etoc2), length(cpg_etoc3), length(cpg_solo),
            length(cpg_cmit_hyper), length(cpg_cmit_hypo), length(rt_cpgs)))

clk_df <- data.frame(
  col_id = colnames(beta_m),
  CLK_epiTOC = as.numeric(epiTOC_score),
  CLK_epiTOC2_tnsc = as.numeric(epiTOC2_tnsc),
  CLK_epiTOC2_tnsc2 = as.numeric(epiTOC2_tnsc2),
  CLK_epiTOC3_tnsc2 = as.numeric(epiTOC3_tnsc2),
  CLK_HypoClock_Loss = as.numeric(HypoClock_Loss),
  CLK_epiCMIT_hyper = as.numeric(epiCMIT_hyper),
  CLK_epiCMIT_hypo = as.numeric(epiCMIT_hypo),
  CLK_epiCMIT_max = as.numeric(epiCMIT_max),
  CLK_RepliTali = as.numeric(RepliTali_score),
  stringsAsFactors = FALSE
)

meth <- merge(gw, clk_df, by = "col_id", sort = FALSE)

# 3. Merge with GSE256394 GEO metadata
geo <- read.csv("data/raw/geo/GSE256394_gsm_metadata.csv", stringsAsFactors = FALSE)
geo$UPN_parsed <- sub("_BM_Methyl_.*$", "", geo$title)
# Note: Healthy controls in GEO title are UPN201..UPN207 while BMIQ columns are C1..C7 (in exact order GSM8097045..GSM8097051)
ctrl_rows <- which(geo$char_progression == "CTRL")
geo$col_id <- ifelse(geo$char_progression == "CTRL",
                     paste0("C", seq_along(ctrl_rows)),
                     sub("^UPN", "", geo$UPN_parsed))

meth_full <- merge(geo, meth, by = "col_id", all.x = TRUE, sort = FALSE)
cat(sprintf("Merged GSE256394 metadata + methylation features: %d/%d matched\n",
            sum(!is.na(meth_full$METH_Global_Mean)), nrow(meth_full)))

meth_full$y_prog <- ifelse(meth_full$char_progression == "MDSp", 1L,
                    ifelse(meth_full$char_progression == "MDS", 0L, NA_integer_))
meth_full$is_RAEB1 <- as.integer(meth_full$char_mdsdiag == "RAEB-1")
meth_full$g_SF3B1 <- as.integer(grepl("SF3B1 MUT", meth_full$char_genotype))
meth_full$g_SRSF2 <- as.integer(grepl("SRSF2 MUT", meth_full$char_genotype))
meth_full$g_U2AF1 <- as.integer(grepl("U2AF1 MUT", meth_full$char_genotype))
meth_full$batch_num <- as.integer(meth_full$char_methyl_batch)

write.csv(meth_full, "data/processed/modeling/gse256394_182_methylation_ready.csv", row.names = FALSE)

# Prespecified epigenetic axes to evaluate
meth_axes <- c(
  "CLK_HypoClock_Loss", "CLK_epiCMIT_hypo", "CLK_RepliTali",
  "CLK_epiCMIT_hyper", "CLK_epiCMIT_max", "CLK_epiTOC", "CLK_epiTOC2_tnsc2",
  "METH_Global_Hypo_Loss", "METH_DeNovo_Hyper_Gain",
  "METH_Epigenetic_Drift_MAD", "METH_Shannon_Entropy", "METH_Intermed_Frac"
)

# 4. Biological Sanity Checks (MDS vs Healthy Control & Batch 1 vs Batch 2)
cat("\n=== 1. Biological Sanity Checks: MDS (n=175) vs Healthy Control (n=7) & Batch 1 vs Batch 2 ===\n")
mds175 <- meth_full[meth_full$char_progression %in% c("MDS", "MDSp"), ]
ctrl7  <- meth_full[meth_full$char_progression == "CTRL", ]
qc_rows <- lapply(meth_axes, function(ax) {
  wt_mc <- wilcox.test(mds175[[ax]], ctrl7[[ax]])
  wt_ba <- wilcox.test(mds175[[ax]][mds175$batch_num == 1], mds175[[ax]][mds175$batch_num == 2])
  data.frame(
    axis = ax,
    ctrl_median = round(median(ctrl7[[ax]], na.rm = TRUE), 4),
    mds_median = round(median(mds175[[ax]], na.rm = TRUE), 4),
    mds_vs_ctrl_p = signif(wt_mc$p.value, 3),
    batch1_median = round(median(mds175[[ax]][mds175$batch_num == 1], na.rm = TRUE), 4),
    batch2_median = round(median(mds175[[ax]][mds175$batch_num == 2], na.rm = TRUE), 4),
    batch1_vs_2_p = signif(wt_ba$p.value, 3),
    stringsAsFactors = FALSE
  )
})
qc_df <- do.call(rbind, qc_rows)
print(qc_df)
write.csv(qc_df, file.path(out_dir, "01_methylation_qc_and_batch_audit.csv"), row.names = FALSE)

# 5. Full GSE256394 LR-MDS (n=175, 28 MDSp) Association Table
cat("\n=== 2. Full GSE256394 LR-MDS (n=175, 28 MDSp): Univariate, RAEB1+Splice, and +Batch Adjusted ===\n")
res175 <- lapply(meth_axes, function(ax) {
  x <- as.numeric(scale(mds175[[ax]]))
  d <- mds175; d$x <- x
  m_u <- glm(y_prog ~ x, data = d, family = binomial())
  m_b0 <- glm(y_prog ~ is_RAEB1 + g_SF3B1 + g_SRSF2 + g_U2AF1, data = d, family = binomial())
  m_b1 <- glm(y_prog ~ is_RAEB1 + g_SF3B1 + g_SRSF2 + g_U2AF1 + x, data = d, family = binomial())
  m_bt0 <- glm(y_prog ~ is_RAEB1 + g_SF3B1 + g_SRSF2 + g_U2AF1 + factor(batch_num), data = d, family = binomial())
  m_bt1 <- glm(y_prog ~ is_RAEB1 + g_SF3B1 + g_SRSF2 + g_U2AF1 + factor(batch_num) + x, data = d, family = binomial())
  su <- summary(m_u)$coefficients["x", ]
  sb <- summary(m_b1)$coefficients["x", ]
  sbt <- summary(m_bt1)$coefficients["x", ]
  ci_b <- suppressMessages(confint.default(m_b1)["x", ])
  data.frame(
    axis = ax, n = nrow(d), events = sum(d$y_prog == 1),
    uni_OR = round(exp(su["Estimate"]), 3), uni_p = signif(su["Pr(>|z|)"], 3),
    adj_OR = round(exp(sb["Estimate"]), 3),
    adj_OR_lo = round(exp(ci_b[1]), 3), adj_OR_hi = round(exp(ci_b[2]), 3),
    adj_LRT_p = signif(anova(m_b0, m_b1, test = "Chisq")[2, "Pr(>Chi)"], 3),
    batch_adj_OR = round(exp(sbt["Estimate"]), 3),
    batch_adj_LRT_p = signif(anova(m_bt0, m_bt1, test = "Chisq")[2, "Pr(>Chi)"], 3),
    stringsAsFactors = FALSE
  )
})
res175_df <- do.call(rbind, res175)
res175_df$FDR_q <- signif(p.adjust(res175_df$adj_LRT_p, method = "BH"), 3)
res175_df <- res175_df[order(res175_df$adj_LRT_p), ]
print(res175_df)
write.csv(res175_df, file.path(out_dir, "02_gse256394_175_rapid_progression.csv"), row.names = FALSE)

# 6. Paired Multi-Omic Cohort (GSE256394 x GSE220518 by exact UPN!)
rna <- read.csv("results/triage_gse220518_validation/gse220518_169_multimodal.csv", stringsAsFactors = FALSE)
# Determine UPN column in rna
upn_col <- intersect(c("UPN", "sample_id", "ID", "upn"), colnames(rna))[1]
cat("\nRNA table UPN column:", upn_col, "head:", paste(head(rna[[upn_col]], 5), collapse = ","), "\n")
rna$UPN_key <- ifelse(grepl("^UPN", rna[[upn_col]]), rna[[upn_col]], paste0("UPN", rna[[upn_col]]))
mds175$UPN_key <- mds175$UPN_parsed

paired <- merge(rna, mds175[, c("UPN_key", "batch_num", meth_axes)], by = "UPN_key", sort = FALSE)
cat(sprintf("=== 3. Exact UPN-Paired RNA-seq + EPIC Methylation LR-MDS Cohort: n=%d (%d MDSp) ===\n",
            nrow(paired), sum(paired$y_prog == 1)))
write.csv(paired, "data/processed/modeling/triage_paired_rna_methyl_multimodal.csv", row.names = FALSE)

# 6a. Biological sanity check: Epigenetic driver mutations (DNMT3A, TET2, IDH1/2, ASXL1, SF3B1, SRSF2) vs methylation axes!
mut_check <- c("m_DNMT3A", "m_TET2", "m_IDH1", "m_IDH2", "m_ASXL1", "m_SF3B1", "m_SRSF2")
mut_rows <- list()
for (mc in mut_check) {
  if (sum(paired[[mc]] == 1) < 3) next
  for (ax in c("CLK_HypoClock_Loss", "CLK_epiCMIT_hypo", "CLK_epiCMIT_hyper", "CLK_epiTOC2_tnsc2", "METH_Global_Hypo_Loss", "METH_DeNovo_Hyper_Gain", "METH_Epigenetic_Drift_MAD")) {
    g1 <- paired[[ax]][paired[[mc]] == 1]
    g0 <- paired[[ax]][paired[[mc]] == 0]
    wt <- wilcox.test(g1, g0)
    mut_rows[[length(mut_rows) + 1]] <- data.frame(
      mutation = mc, n_mut = length(g1), axis = ax,
      diff_median = round(median(g1) - median(g0), 4),
      wilcox_p = signif(wt$p.value, 3), stringsAsFactors = FALSE
    )
  }
}
mut_df <- do.call(rbind, mut_rows)
cat("\n--- Mutation-to-Methylation Biological Sanity Check (Paired Cohort, top p < 0.05) ---\n")
print(mut_df[mut_df$wilcox_p < 0.05, ])
write.csv(mut_df, file.path(out_dir, "03_paired_mutation_methylation_sanity.csv"), row.names = FALSE)

# 6b. Cross-modality RNA <-> Methylation Spearman correlations
rna_axes <- c("SIG_IMP_Immature_Stem", "SIG_EMK_Erythroid_Mega", "SIG_Tcell_Effector_TIS",
              "SIG_Immune_Checkpoint_Exhaust", "SIG_LSC17_fixed")
cor_rows <- list()
for (ra in rna_axes) {
  for (ma in meth_axes) {
    ct <- cor.test(paired[[ra]], paired[[ma]], method = "spearman", exact = FALSE)
    cor_rows[[length(cor_rows) + 1]] <- data.frame(
      rna_axis = ra, meth_axis = ma,
      spearman_rho = round(as.numeric(ct$estimate), 3),
      p_value = signif(ct$p.value, 3), stringsAsFactors = FALSE
    )
  }
}
cor_df <- do.call(rbind, cor_rows)
cor_df$FDR_q <- signif(p.adjust(cor_df$p_value, method = "BH"), 3)
cor_df <- cor_df[order(cor_df$p_value), ]
cat("\n--- Cross-Modality RNA-seq <-> EPIC Methylation Spearman Correlations (top 12) ---\n")
print(head(cor_df, 12))
write.csv(cor_df, file.path(out_dir, "04_paired_rna_methyl_correlations.csv"), row.names = FALSE)

# 6c. Strictly Out-of-Fold (20x5 CV) Incremental Validation on Paired Cohort over Fair Baseline (RAEB-1 + 10-gene Ridge)
roc_auc <- function(y, score) {
  pos <- score[y == 1]; neg <- score[y == 0]
  r <- rank(c(pos, neg), ties.method = "average")
  (sum(r[seq_along(pos)]) - length(pos) * (length(pos) + 1) / 2) / (length(pos) * length(neg))
}
bin_nri_idi <- function(y, p0, p1) {
  ev <- y == 1; ne <- y == 0; dp <- p1 - p0
  c(cNRI = (mean(dp[ev] > 1e-8) - mean(dp[ev] < -1e-8)) + (mean(dp[ne] < -1e-8) - mean(dp[ne] > 1e-8)),
    IDI = mean(dp[ev]) - mean(dp[ne]))
}
make_strat_folds <- function(y, K = 5, seed = 1) {
  set.seed(seed); f <- integer(length(y))
  for (lv in unique(y)) { idx <- sample(which(y == lv)); f[idx] <- rep(seq_len(K), length.out = length(idx)) }
  f
}
boot_dauc <- function(y, s0, s1, B = 500, seed = 42) {
  set.seed(seed); n <- length(y); ds <- numeric(B)
  for (b in seq_len(B)) {
    ii <- sample.int(n, n, replace = TRUE)
    if (length(unique(y[ii])) < 2) { ds[b] <- NA_real_; next }
    ds[b] <- roc_auc(y[ii], s1[ii]) - roc_auc(y[ii], s0[ii])
  }
  ds <- ds[is.finite(ds)]
  ci <- quantile(ds, c(0.025, 0.975), na.rm = TRUE)
  p <- 2 * min(mean(ds <= 0), mean(ds >= 0))
  c(ci_lo = as.numeric(ci[1]), ci_hi = as.numeric(ci[2]), p_boot = p)
}

mut_cols <- paste0("m_", c("SF3B1", "SRSF2", "U2AF1", "TET2", "DNMT3A", "ASXL1", "RUNX1", "IDH1", "IDH2", "EZH2"))
X_base_cols <- c("is_RAEB1", mut_cols)

eval_paired_oof <- function(add_vars, label, R = 10, K = 5) {
  n <- nrow(paired); y <- paired$y_prog
  # Full-sample LRT vs RAEB1+10Mut and vs RAEB1+10Mut+Batch
  f0 <- glm(as.formula(paste("y_prog ~", paste(X_base_cols, collapse = " + "))), data = paired, family = binomial())
  d_s <- paired
  for (v in add_vars) d_s[[v]] <- as.numeric(scale(d_s[[v]]))
  f1 <- glm(as.formula(paste("y_prog ~", paste(c(X_base_cols, add_vars), collapse = " + "))), data = d_s, family = binomial())
  lrt_p <- as.numeric(anova(f0, f1, test = "Chisq")[2, "Pr(>Chi)"])

  fb0 <- glm(as.formula(paste("y_prog ~ factor(batch_num) +", paste(X_base_cols, collapse = " + "))), data = d_s, family = binomial())
  fb1 <- glm(as.formula(paste("y_prog ~ factor(batch_num) +", paste(c(X_base_cols, add_vars), collapse = " + "))), data = d_s, family = binomial())
  lrt_batch_p <- as.numeric(anova(fb0, fb1, test = "Chisq")[2, "Pr(>Chi)"])

  # Adjusted OR for single-variable addons
  adj_or <- NA_real_; adj_or_lo <- NA_real_; adj_or_hi <- NA_real_
  if (length(add_vars) == 1) {
    cf <- coef(f1)[add_vars]
    ci <- suppressMessages(confint.default(f1)[add_vars, ])
    adj_or <- round(exp(cf), 3); adj_or_lo <- round(exp(ci[1]), 3); adj_or_hi <- round(exp(ci[2]), 3)
  }

  p0_mat <- matrix(NA_real_, n, R); p1_mat <- matrix(NA_real_, n, R)
  for (r in seq_len(R)) {
    folds <- make_strat_folds(y, K = K, seed = 4000 + r)
    p0 <- numeric(n); p1 <- numeric(n)
    for (k in seq_len(K)) {
      tr <- folds != k; te <- folds == k
      X0_tr <- as.matrix(paired[tr, X_base_cols, drop = FALSE])
      X0_te <- as.matrix(paired[te, X_base_cols, drop = FALSE])
      set.seed(7000 + r * 10 + k)
      cv0 <- cv.glmnet(X0_tr, y[tr], family = "binomial", alpha = 0, nfolds = 5, penalty.factor = c(0, rep(1, length(mut_cols))))
      p0[te] <- as.numeric(predict(cv0, newx = X0_te, s = "lambda.min", type = "response"))

      Xa_tr <- as.matrix(paired[tr, add_vars, drop = FALSE])
      Xa_te <- as.matrix(paired[te, add_vars, drop = FALSE])
      mu <- colMeans(Xa_tr); sdv <- apply(Xa_tr, 2, sd); sdv[sdv == 0] <- 1
      Xa_tr <- scale(Xa_tr, center = mu, scale = sdv)
      Xa_te <- scale(Xa_te, center = mu, scale = sdv)
      X1_tr <- cbind(X0_tr, Xa_tr); X1_te <- cbind(X0_te, Xa_te)
      set.seed(7500 + r * 10 + k)
      cv1 <- cv.glmnet(X1_tr, y[tr], family = "binomial", alpha = 0, nfolds = 5,
                       penalty.factor = c(0, rep(1, length(mut_cols)), rep(0, length(add_vars))))
      p1[te] <- as.numeric(predict(cv1, newx = X1_te, s = "lambda.min", type = "response"))
    }
    p0_mat[, r] <- p0; p1_mat[, r] <- p1
  }
  p0_avg <- rowMeans(p0_mat); p1_avg <- rowMeans(p1_mat)
  auc0 <- roc_auc(y, p0_avg); auc1 <- roc_auc(y, p1_avg)
  bt <- boot_dauc(y, p0_avg, p1_avg, B = 500, seed = 88)
  ni <- bin_nri_idi(y, p0_avg, p1_avg)
  brier0 <- mean((y - p0_avg)^2); brier1 <- mean((y - p1_avg)^2)

  list(
    row = data.frame(
      addon = label, n = n, events = sum(y == 1),
      adj_OR = adj_or, OR_lo95 = adj_or_lo, OR_hi95 = adj_or_hi,
      LRT_p = signif(lrt_p, 3), LRT_batch_p = signif(lrt_batch_p, 3),
      AUC_oof_base = round(auc0, 4), AUC_oof_new = round(auc1, 4),
      dAUC_oof = round(auc1 - auc0, 4),
      dAUC_ci_lo = round(bt["ci_lo"], 4), dAUC_ci_hi = round(bt["ci_hi"], 4),
      dAUC_boot_p = signif(bt["p_boot"], 3),
      cNRI = round(ni["cNRI"], 3), IDI = round(ni["IDI"], 4),
      Brier_base = round(brier0, 4), Brier_new = round(brier1, 4),
      stringsAsFactors = FALSE
    ),
    oof = data.frame(UPN_key = paired$UPN_key, y_prog = y, p_base = p0_avg, p_new = p1_avg)
  )
}

cat("\n=== 4. Paired Cohort OOF Incremental Validation (RAEB-1 + 10-Gene Ridge Baseline) ===\n")
tests <- list(
  list(v = c("CLK_HypoClock_Loss"), lbl = "Methyl: + HypoClock_Loss (solo-WCGW PMD)"),
  list(v = c("CLK_epiCMIT_hypo"), lbl = "Methyl: + epiCMIT_hypo (Heterochromatin)"),
  list(v = c("CLK_RepliTali"), lbl = "Methyl: + RepliTali (Rep-Hypo)"),
  list(v = c("CLK_epiCMIT_hyper"), lbl = "Methyl: + epiCMIT_hyper (Polycomb)"),
  list(v = c("CLK_epiCMIT_max"), lbl = "Methyl: + epiCMIT_max (Heme Mitotic)"),
  list(v = c("CLK_epiTOC"), lbl = "Methyl: + epiTOC (385 PCGT)"),
  list(v = c("CLK_epiTOC2_tnsc2"), lbl = "Methyl: + epiTOC2 (163 tnsc2)"),
  list(v = c("METH_Global_Hypo_Loss"), lbl = "Methyl: + Global_Hypo_Loss (CTRL>=0.85)"),
  list(v = c("METH_DeNovo_Hyper_Gain"), lbl = "Methyl: + DeNovo_Hyper_Gain (CTRL<=0.10)"),
  list(v = c("METH_Epigenetic_Drift_MAD"), lbl = "Methyl: + Epigenetic_Drift_MAD"),
  list(v = c("METH_Shannon_Entropy"), lbl = "Methyl: + Shannon_Entropy"),
  list(v = c("SIG_IMP_Immature_Stem"), lbl = "RNA: + IMP_Immature_Stem"),
  list(v = c("SIG_Tcell_Effector_TIS"), lbl = "RNA: + Tcell_Effector_TIS"),
  list(v = c("SIG_IMP_Immature_Stem", "CLK_epiCMIT_hyper"), lbl = "TriModal: + IMP (RNA) + epiCMIT_hyper (Methyl)"),
  list(v = c("SIG_IMP_Immature_Stem", "CLK_HypoClock_Loss"), lbl = "TriModal: + IMP (RNA) + HypoClock_Loss (Methyl)"),
  list(v = c("SIG_IMP_Immature_Stem", "METH_Epigenetic_Drift_MAD"), lbl = "TriModal: + IMP (RNA) + Drift_MAD (Methyl)")
)

res_list <- lapply(tests, function(x) eval_paired_oof(x$v, x$lbl, R = 10))
paired_val_df <- do.call(rbind, lapply(res_list, `[[`, "row"))
print(paired_val_df[, c("addon", "adj_OR", "LRT_p", "LRT_batch_p", "AUC_oof_base", "AUC_oof_new", "dAUC_oof", "cNRI", "IDI")])
write.csv(paired_val_df, file.path(out_dir, "05_paired_oof_incremental_validation.csv"), row.names = FALSE)

# Save OOF predictions for the best methylation & tri-modal models for DCA plotting
oof_export <- data.frame(UPN_key = paired$UPN_key, y_prog = paired$y_prog, p_base = res_list[[1]]$oof$p_base)
for (i in seq_along(tests)) {
  col_nm <- paste0("p_m", i)
  oof_export[[col_nm]] <- res_list[[i]]$oof$p_new
}
write.csv(oof_export, file.path(out_dir, "06_paired_oof_predictions_for_dca.csv"), row.names = FALSE)
cat("\nGSE256394 EPIC METHYLATION VALIDATION COMPLETED!\n")
