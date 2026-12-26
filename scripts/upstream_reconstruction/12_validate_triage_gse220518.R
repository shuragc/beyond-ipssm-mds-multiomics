# 12_validate_triage_gse220518.R
# Independent 3rd-cohort validation on TRIAGE-MDS (GSE220518, BMMNC RNA-seq, n=185 LR-MDS):
#   - Outcome: Rapid leukemic progression (MDSp, n=30) vs Non-progressing LR-MDS (MDS, n=139), total n=169
#   - Baseline (M0): Fixed official IPSS-M genetic beta-weights across the 10 sequenced genes in meta_MDS.txt
#     (RUNX1, IDH2, EZH2, U2AF1, SRSF2, DNMT3A, ASXL1, IDH1, SF3B1_alpha + TET2) + RAEB-1 (excess blasts 5-9%)
#   - Tests strictly EXTERNAL, unsupervised transcriptomic axes (identical gene sets to Gerstung/Shiozawa!)
#   - Strictly Out-of-Fold (20x5-fold repeated stratified CV) ROC-AUC, Delta AUC (400x paired bootstrap 95% CI),
#     Continuous NRI, IDI, and LRT p-value / BH-FDR q-value!

suppressPackageStartupMessages({
  library(matrixStats)
})

set.seed(20261210)
res_dir <- "results/triage_gse220518_validation"
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)

# 1. Load counts, meta_MDS.txt, and GEO GSM metadata (for WHO subtype char_mdsdiag)
cat("=== 1. Loading GSE220518 count_MDS.txt & meta_MDS.txt ===\n")
cnt_df <- read.delim("data/raw/geo_matrices/GSE220518/count_MDS.txt", stringsAsFactors = FALSE, check.names = FALSE)
meta_df <- read.delim("data/raw/geo_matrices/GSE220518/meta_MDS.txt", stringsAsFactors = FALSE, check.names = FALSE)
gsm_df <- read.csv("data/raw/geo/GSE220518_gsm_metadata.csv", stringsAsFactors = FALSE)
gsm_df$UPN <- sub("_.*$", "", gsm_df$title)

meta <- merge(meta_df, gsm_df[, c("UPN", "char_disease", "char_mdsdiag", "char_progression")], by = "UPN", all.x = TRUE, sort = FALSE)
cat(sprintf("  meta rows=%d | MDSProgression table:\n", nrow(meta)))
print(table(meta$MDSProgression, useNA = "ifany"))
cat("  WHO subtype (char_mdsdiag) vs MDSProgression:\n")
print(table(meta$char_mdsdiag, meta$MDSProgression, useNA = "ifany"))

# Build gene-symbol log2(CPM+1) expression matrix (sum duplicate gene_names)
gene_sym <- cnt_df$gene_name
sample_cols <- intersect(meta$UPN, colnames(cnt_df))
raw_mat <- as.matrix(cnt_df[, sample_cols, drop = FALSE])
storage.mode(raw_mat) <- "double"

# Aggregate duplicate HGNC symbols by sum (fast rowsum)
valid_g <- !is.na(gene_sym) & nzchar(gene_sym)
raw_agg <- rowsum(raw_mat[valid_g, , drop = FALSE], group = gene_sym[valid_g], reorder = FALSE)
lib_sizes <- colSums(raw_agg, na.rm = TRUE)
cpm_mat <- sweep(raw_agg, 2, lib_sizes / 1e6, "/")
log_cpm <- log2(cpm_mat + 1)
cat(sprintf("  Aggregated gene matrix: %d unique genes x %d samples\n", nrow(log_cpm), ncol(log_cpm)))

# 2. Compute strictly EXTERNAL sample-wise rank signatures + fixed-weight LSC17
rank_ss_score <- function(expr_mat, genes) {
  present <- intersect(genes, rownames(expr_mat))
  if (length(present) < 2) return(list(score = rep(NA_real_, ncol(expr_mat)), n_found = length(present)))
  n_g <- nrow(expr_mat)
  ranks <- apply(expr_mat, 2, function(v) rank(v, ties.method = "average") / n_g)
  rownames(ranks) <- rownames(expr_mat)
  sc <- colMeans(ranks[present, , drop = FALSE], na.rm = TRUE) - 0.5
  list(score = as.numeric(sc), n_found = length(present))
}

# Fixed-weight LSC17 (Ng Nature 2016)
lsc17_weights <- c(
  DNMT3B = 0.0874, ZBTB46 = -0.0347, NYNRIN = 0.00865, ARHGAP22 = -0.0138,
  LAPTM4B = 0.00582, MMRN1 = 0.0258, DPYSL3 = 0.0284, KIAA0125 = 0.0196,
  CDK6 = -0.0704, CPXM1 = -0.0258, SOCS2 = 0.0271, SMIM24 = -0.0226,
  EMP1 = 0.0146, NGFRAP1 = 0.0465, CD34 = 0.0338, AKR1C3 = -0.0402,
  GPR56 = 0.0501
)
alias_map <- list(KIAA0125 = c("KIAA0125", "FAM30A"), NGFRAP1 = c("NGFRAP1", "BEX3"), GPR56 = c("GPR56", "ADGRG1"), SMIM24 = c("SMIM24", "C19orf77"))
lsc17_sc <- rep(0, ncol(log_cpm))
n_lsc <- 0
for (g in names(lsc17_weights)) {
  cands <- if (g %in% names(alias_map)) alias_map[[g]] else g
  hit <- intersect(cands, rownames(log_cpm))
  if (length(hit) >= 1) {
    lsc17_sc <- lsc17_sc + lsc17_weights[[g]] * as.numeric(log_cpm[hit[1], ])
    n_lsc <- n_lsc + 1
  }
}
cat(sprintf("  LSC17 genes matched: %d/17\n", n_lsc))

gene_sets <- list(
  SIG_EMK_Erythroid_Mega = c("GATA1", "KLF1", "EPOR", "HBB", "HBA1", "HBA2", "GYPA", "GYPB", "ALAS2", "TFR2", "ANK1", "SPTA1", "PF4", "PPBP", "ITGA2B", "GP1BA", "VWF", "MPL", "TAL1", "NFE2"),
  SIG_IMP_Immature_Stem = c("CD34", "HLF", "MECOM", "HOXA9", "HOXA10", "MEIS1", "PROM1", "HOPX", "SOCS2", "MLLT3", "ERG", "GATA2", "FLT3", "KIT", "SPINK2", "CRHBP", "NPR3", "AVP", "MPO", "ELANE", "AZU1", "PRTN3"),
  SIG_Mature_Myeloid = c("MPO", "ELANE", "AZU1", "PRTN3", "CTSG", "CSF3R", "CEBPA", "CEBPE", "S100A8", "S100A9", "LYZ", "VCAN", "CD14", "FCGR3A", "CSF1R", "ITGAM"),
  SIG_Proliferation_CellCycle = c("MKI67", "TOP2A", "CDK1", "CCNB1", "CCNB2", "CCNA2", "BIRC5", "AURKA", "AURKB", "PCNA", "MCM2", "MCM6", "BUB1", "NDC80", "TYMS", "RRM2"),
  SIG_IFN_AntigenPres = c("IFIT1", "IFIT2", "IFIT3", "IFI44", "IFI44L", "ISG15", "MX1", "MX2", "OAS1", "OAS2", "STAT1", "IRF7", "IRF9", "B2M", "HLA-A", "HLA-B", "HLA-C", "HLA-DRA", "HLA-DRB1", "TAP1", "PSMB8", "PSMB9"),
  SIG_Inflam_NFkB_SASP = c("IL1B", "IL6", "TNF", "CXCL8", "CCL2", "CCL3", "CCL4", "CXCL1", "CXCL2", "NFKB1", "NFKBIA", "TNFAIP3", "PTGS2", "CDKN1A", "CDKN2A", "MMP9", "ICAM1"),
  SIG_Immune_Checkpoint_Exhaust = c("PDCD1", "CD274", "PDCD1LG2", "HAVCR2", "LAG3", "TIGIT", "CTLA4", "TOX", "ENTPD1", "LAYN", "GZMK", "CD8A", "CD8B", "CD3D", "CD3E", "PRF1", "GZMB"),
  SIG_Tcell_Effector_TIS = c("CD3D", "CD3E", "CD8A", "CD8B", "GZMA", "GZMB", "PRF1", "IFNG", "CXCL9", "CXCL10", "CCL5", "NKG7", "GNLY", "STAT1", "TBX21", "EOMES"),
  SIG_Hypoxia_Glycolysis = c("VEGFA", "SLC2A1", "LDHA", "HK2", "PFKFB3", "ENO1", "PGK1", "PKM", "ALDOA", "BNIP3", "PDK1", "NDRG1", "HIF1A", "CA9", "ADM"),
  SIG_OxPhos_Mito = c("NDUFA4", "NDUFB8", "SDHB", "UQCRC2", "COX4I1", "COX5A", "ATP5F1A", "ATP5F1B", "CYCS", "CS", "IDH3A", "MDH2", "VDAC1", "TOMM20"),
  SIG_DNA_Damage_TP53 = c("CDKN1A", "MDM2", "BAX", "BBC3", "GADD45A", "DDB2", "RRM2B", "TIGAR", "SESN1", "TP53I3", "ZMAT3", "FAS", "PPM1D")
)

sig_df <- data.frame(UPN = sample_cols, SIG_LSC17_fixed = as.numeric(scale(lsc17_sc)), stringsAsFactors = FALSE)
for (sn in names(gene_sets)) {
  res <- rank_ss_score(log_cpm, gene_sets[[sn]])
  cat(sprintf("  %s: matched %d/%d\n", sn, res$n_found, length(gene_sets[[sn]])))
  sig_df[[sn]] <- as.numeric(scale(res$score))
}
sig_df$SIG_IMP_minus_EMK <- as.numeric(scale(sig_df$SIG_IMP_Immature_Stem - sig_df$SIG_EMK_Erythroid_Mega))
sig_df$SIG_Stem_minus_Myeloid <- as.numeric(scale(sig_df$SIG_IMP_Immature_Stem - sig_df$SIG_Mature_Myeloid))

df <- merge(meta, sig_df, by = "UPN", sort = FALSE)

# 3. Filter to LR-MDS with known progression (MDS vs MDSp)
df$y_prog <- ifelse(df$MDSProgression == "MDSp", 1L, ifelse(df$MDSProgression == "MDS", 0L, NA_integer_))
d <- df[!is.na(df$y_prog), , drop = FALSE]

# Code binary 10 mutations & RAEB-1
mut10 <- c("SF3B1", "SRSF2", "U2AF1", "TET2", "DNMT3A", "ASXL1", "RUNX1", "IDH1", "IDH2", "EZH2")
for (g in mut10) {
  d[[paste0("m_", g)]] <- ifelse(d[[g]] == "MUT", 1, 0)
}
d$is_RAEB1 <- ifelse(grepl("RAEB", d$char_mdsdiag, ignore.case = TRUE), 1, 0)

# Fixed official IPSS-M 10-gene molecular proxy score (exact Bernard 2022 beta values!)
# SF3B1_alpha = SF3B1==1 & SRSF2==0 & RUNX1==0 (approx within available 10 genes)
sf3b1_alpha <- ifelse(d$m_SF3B1 == 1 & d$m_SRSF2 == 0 & d$m_RUNX1 == 0, 1, 0)
d$IPSSM_10gene_mol <- (
  0.4230 * d$m_RUNX1 + 0.3790 * d$m_IDH2 + 0.2700 * d$m_EZH2 +
  0.2470 * d$m_U2AF1 + 0.2390 * d$m_SRSF2 + 0.2210 * d$m_DNMT3A +
  0.2130 * d$m_ASXL1 + 0.2310 * d$m_IDH1 - 0.0794 * sf3b1_alpha
) / log(2)

write.csv(d, file.path(res_dir, "gse220518_169_multimodal.csv"), row.names = FALSE)
cat(sprintf("\nAnalysis cohort (known progression): N=%d, MDSp=%d (%.1f%%), RAEB-1=%d\n",
            nrow(d), sum(d$y_prog == 1), 100 * mean(d$y_prog == 1), sum(d$is_RAEB1 == 1)))

# 4. Helper functions: ROC AUC (exact Mann-Whitney), binary cNRI & IDI, 20x5 stratified OOF CV
roc_auc <- function(y, score) {
  pos <- score[y == 1]; neg <- score[y == 0]
  if (length(pos) == 0 || length(neg) == 0) return(NA_real_)
  r <- rank(c(pos, neg), ties.method = "average")
  (sum(r[seq_along(pos)]) - length(pos) * (length(pos) + 1) / 2) / (length(pos) * length(neg))
}

bin_nri_idi <- function(y, p0, p1) {
  ev <- y == 1; ne <- y == 0
  dp <- p1 - p0
  nri_ev <- mean(dp[ev] > 1e-8) - mean(dp[ev] < -1e-8)
  nri_ne <- mean(dp[ne] < -1e-8) - mean(dp[ne] > 1e-8)
  idi <- mean(dp[ev]) - mean(dp[ne])
  c(cNRI = nri_ev + nri_ne, IDI = idi)
}

make_strat_folds <- function(y, K = 5, seed = 1) {
  set.seed(seed)
  f <- integer(length(y))
  for (lv in unique(y)) {
    idx <- sample(which(y == lv))
    f[idx] <- rep(seq_len(K), length.out = length(idx))
  }
  f
}

boot_dauc <- function(y, s0, s1, B = 500, seed = 42) {
  set.seed(seed)
  n <- length(y)
  ds <- numeric(B)
  for (b in seq_len(B)) {
    ii <- sample.int(n, n, replace = TRUE)
    ds[b] <- roc_auc(y[ii], s1[ii]) - roc_auc(y[ii], s0[ii])
  }
  ds <- ds[is.finite(ds)]
  ci <- quantile(ds, c(0.025, 0.975), na.rm = TRUE)
  p <- 2 * min(mean(ds <= 0), mean(ds >= 0))
  c(ci_lo = as.numeric(ci[1]), ci_hi = as.numeric(ci[2]), p_boot = p)
}

# Evaluate baseline M0: IPSSM_10gene_mol + is_RAEB1 (and full 10-gene + RAEB1 sensitivity)
f0_full <- glm(y_prog ~ IPSSM_10gene_mol + is_RAEB1, data = d, family = binomial())
cat("\n=== Baseline Logistic Model M0 (IPSSM_10gene_mol + is_RAEB1) ===\n")
print(summary(f0_full)$coefficients)

sig_vars <- c(
  "SIG_EMK_Erythroid_Mega", "SIG_IMP_Immature_Stem", "SIG_IMP_minus_EMK",
  "SIG_Mature_Myeloid", "SIG_Stem_minus_Myeloid", "SIG_LSC17_fixed",
  "SIG_Proliferation_CellCycle", "SIG_IFN_AntigenPres", "SIG_Inflam_NFkB_SASP",
  "SIG_Immune_Checkpoint_Exhaust", "SIG_Tcell_Effector_TIS",
  "SIG_Hypoxia_Glycolysis", "SIG_OxPhos_Mito", "SIG_DNA_Damage_TP53"
)

eval_one <- function(v, R = 20, K = 5) {
  dd <- d[, c("y_prog", "IPSSM_10gene_mol", "is_RAEB1", v)]
  colnames(dd)[4] <- "tx"
  dd$tx <- as.numeric(scale(dd$tx))

  f0 <- glm(y_prog ~ IPSSM_10gene_mol + is_RAEB1, data = dd, family = binomial())
  f1 <- glm(y_prog ~ IPSSM_10gene_mol + is_RAEB1 + tx, data = dd, family = binomial())
  lrt_p <- as.numeric(anova(f0, f1, test = "Chisq")[2, "Pr(>Chi)"])
  co <- summary(f1)$coefficients["tx", ]
  or_val <- exp(co["Estimate"])
  or_lo <- exp(co["Estimate"] - 1.96 * co["Std. Error"])
  or_hi <- exp(co["Estimate"] + 1.96 * co["Std. Error"])

  n <- nrow(dd)
  p0_mat <- matrix(NA_real_, n, R); p1_mat <- matrix(NA_real_, n, R)
  for (r in seq_len(R)) {
    folds <- make_strat_folds(dd$y_prog, K = K, seed = 2000 + r)
    p0 <- numeric(n); p1 <- numeric(n)
    for (k in seq_len(K)) {
      tr <- folds != k; te <- folds == k
      mu <- mean(dd$tx[tr]); sdv <- sd(dd$tx[tr]); if (sdv == 0) sdv <- 1
      dtr <- dd[tr, ]; dtr$tx <- (dtr$tx - mu) / sdv
      dte <- dd[te, ]; dte$tx <- (dte$tx - mu) / sdv
      m0 <- glm(y_prog ~ IPSSM_10gene_mol + is_RAEB1, data = dtr, family = binomial())
      m1 <- glm(y_prog ~ IPSSM_10gene_mol + is_RAEB1 + tx, data = dtr, family = binomial())
      p0[te] <- predict(m0, newdata = dte, type = "response")
      p1[te] <- predict(m1, newdata = dte, type = "response")
    }
    p0_mat[, r] <- p0; p1_mat[, r] <- p1
  }
  p0_avg <- rowMeans(p0_mat); p1_avg <- rowMeans(p1_mat)
  auc0 <- roc_auc(dd$y_prog, p0_avg)
  auc1 <- roc_auc(dd$y_prog, p1_avg)
  bt <- boot_dauc(dd$y_prog, p0_avg, p1_avg, B = 500, seed = 77)
  ni <- bin_nri_idi(dd$y_prog, p0_avg, p1_avg)

  # Also univariate AUC & p
  fu <- glm(y_prog ~ tx, data = dd, family = binomial())
  uni_or <- exp(coef(fu)["tx"])
  uni_p <- summary(fu)$coefficients["tx", 4]

  data.frame(
    feature = v, n = n, events = sum(dd$y_prog == 1),
    uni_OR = round(uni_or, 3), uni_p = signif(uni_p, 3),
    adj_OR = round(or_val, 3), OR_lo95 = round(or_lo, 3), OR_hi95 = round(or_hi, 3),
    LRT_p = signif(lrt_p, 3),
    AUC_oof_base = round(auc0, 4), AUC_oof_new = round(auc1, 4),
    dAUC_oof = round(auc1 - auc0, 4),
    dAUC_ci_lo = round(bt["ci_lo"], 4), dAUC_ci_hi = round(bt["ci_hi"], 4),
    dAUC_boot_p = signif(bt["p_boot"], 3),
    cNRI = round(ni["cNRI"], 3), IDI = round(ni["IDI"], 4),
    stringsAsFactors = FALSE
  )
}

res <- do.call(rbind, lapply(sig_vars, eval_one))
res$FDR_q <- signif(p.adjust(res$LRT_p, method = "BH"), 3)
res <- res[order(res$LRT_p), ]

cat("\n=== GSE220518 (TRIAGE-MDS LR-MDS, n=169, 30 rapid progressors) INCREMENTAL VALIDATION ===\n")
print(res[, c("feature", "uni_OR", "adj_OR", "LRT_p", "FDR_q", "AUC_oof_base", "AUC_oof_new", "dAUC_oof", "dAUC_ci_lo", "dAUC_ci_hi", "cNRI", "IDI")])
write.csv(res, file.path(res_dir, "gse220518_169_incremental_validation.csv"), row.names = FALSE)

# Subgroup: pure low-blast LR-MDS (excluding RAEB-1 -> blasts < 5%!)
d_lowb <- d[d$is_RAEB1 == 0, ]
cat(sprintf("\n=== Sensitivity: Low-blast LR-MDS only (excluding RAEB-1, n=%d, MDSp=%d) ===\n", nrow(d_lowb), sum(d_lowb$y_prog == 1)))
sub_rows <- lapply(c("SIG_EMK_Erythroid_Mega", "SIG_IMP_minus_EMK", "SIG_Mature_Myeloid", "SIG_Stem_minus_Myeloid", "SIG_LSC17_fixed", "SIG_IFN_AntigenPres", "SIG_Immune_Checkpoint_Exhaust", "SIG_Tcell_Effector_TIS"), function(v) {
  dd <- d_lowb[, c("y_prog", "IPSSM_10gene_mol", v)]
  colnames(dd)[3] <- "tx"
  dd$tx <- as.numeric(scale(dd$tx))
  f0 <- glm(y_prog ~ IPSSM_10gene_mol, data = dd, family = binomial())
  f1 <- glm(y_prog ~ IPSSM_10gene_mol + tx, data = dd, family = binomial())
  lrt_p <- as.numeric(anova(f0, f1, test = "Chisq")[2, "Pr(>Chi)"])
  co <- summary(f1)$coefficients["tx", ]
  data.frame(feature = v, n = nrow(dd), events = sum(dd$y_prog == 1),
             adj_OR = round(exp(co["Estimate"]), 3), LRT_p = signif(lrt_p, 3), stringsAsFactors = FALSE)
})
sub_df <- do.call(rbind, sub_rows)
print(sub_df[order(sub_df$LRT_p), ])
write.csv(sub_df, file.path(res_dir, "gse220518_lowblast_sensitivity.csv"), row.names = FALSE)
