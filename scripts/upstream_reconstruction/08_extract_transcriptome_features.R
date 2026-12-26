# 08_extract_transcriptome_features.R
# Builds leak-free, standardized multi-modal modeling datasets for:
#   1. Shiozawa 2017 BMMNC94 (n=94; 73 pure MDS; 87 non-overlapping with IPSSMstudy)
#      - Official IPSS-M scores + 65 biological RNA-seq signatures + unsupervised domain PCs + TE summary scores
#   2. Gerstung 2015 GSE58831 x GSE19429 (n=91 sequenced MDS with full 20,834-gene CD34+ expression)
#      - Official IPSS-M scores + precomputed Karimi singscores (6) + fixed-weight LSC17 (Ng Nature 2016)
#        + Shiozawa-inspired EMK/IMP lineage scores + Immune/IFN/Proliferation/Hypoxia/OxPhos hallmarks

suppressPackageStartupMessages({
  library(matrixStats)
})

out_dir <- "data/processed/modeling"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Helper: rank-based single-sample gene-set score (singscore-like, strictly sample-wise, zero cross-sample leakage!)
rank_ss_score <- function(expr_mat, genes) {
  present <- intersect(genes, rownames(expr_mat))
  if (length(present) < 2) return(list(score = rep(NA_real_, ncol(expr_mat)), n_found = length(present), genes = present))
  # Within each sample, rank genes from 0 to 1
  n_genes <- nrow(expr_mat)
  ranks <- apply(expr_mat, 2, function(v) rank(v, ties.method = "average") / n_genes)
  rownames(ranks) <- rownames(expr_mat)
  sc <- colMeans(ranks[present, , drop = FALSE], na.rm = TRUE) - 0.5
  list(score = as.numeric(sc), n_found = length(present), genes = present)
}

# Helper: unsupervised domain PC1 (oriented to correlate positively with mean z-score of domain)
domain_pc1 <- function(df_sub) {
  M <- scale(as.matrix(df_sub))
  # Replace any constant col
  keep <- apply(M, 2, function(x) all(is.finite(x)) && sd(x) > 0)
  M <- M[, keep, drop = FALSE]
  pc <- prcomp(M, center = FALSE, scale. = FALSE)$x[, 1]
  avg <- rowMeans(M)
  if (cor(pc, avg, use = "complete.obs") < 0) pc <- -pc
  as.numeric(scale(pc))
}

# ==============================================================================
# 1. SHIOZAWA 2017 BMMNC94
# ==============================================================================
cat("=== 1. Building Shiozawa BMMNC94 multimodal table ===\n")
shio_ipssm <- read.csv("data/processed/ipssm_scored/shiozawa_bmmnc94_ipssm_scored.csv", stringsAsFactors = FALSE)
shio_tx <- read.csv("data/processed/audit_tables/shiozawa_bmmnc94_transcriptome_scores.csv", stringsAsFactors = FALSE, check.names = FALSE)

# Load TE matrix (67 x 94)
e_te <- new.env()
load("data/raw/github/Karimi-Lab__MDS_MOFA/Data/MDS_BMMNC_data/MDS_BMMNC_TE_df_newCat.Rda", envir = e_te)
te_mat <- as.matrix(e_te$bmmnc_te_df) # rows=TE, cols=PV ids
# Compute log2(1+x) TE class summaries (LINE, SINE, LTR, DNA, overall TE PC1)
te_log <- log2(pmax(te_mat, 0) + 1)
te_df <- data.frame(
  ID = colnames(te_log),
  TE_LINE_log2 = if ("LINE" %in% rownames(te_log)) as.numeric(te_log["LINE", ]) else NA_real_,
  TE_LTR_log2 = if ("LTR" %in% rownames(te_log)) as.numeric(te_log["LTR", ]) else NA_real_,
  TE_SINE_log2 = if ("SINE" %in% rownames(te_log)) as.numeric(te_log["SINE", ]) else NA_real_,
  TE_DNA_log2 = if ("DNA" %in% rownames(te_log)) as.numeric(te_log["DNA", ]) else NA_real_,
  stringsAsFactors = FALSE
)
# Subfamily TE PC1 (rows containing ":")
te_sub <- te_log[grepl(":", rownames(te_log)) & !grepl("Unknown", rownames(te_log)), , drop = FALSE]
te_df$TE_subfamily_PC1 <- domain_pc1(t(te_sub))

# Group the 65 biological RNA-seq signatures into pre-specified unsupervised biological domains
tx_cols <- setdiff(colnames(shio_tx), "ID")
aging_cols <- tx_cols[grepl("^Aging_", tx_cols)]
cell_cols <- tx_cols[grepl("^Cellular_Decomposition_", tx_cols)]
imm_cols <- tx_cols[grepl("^Immunology_", tx_cols)]

# Curated key biological axes (strictly literature-defined, unsupervised)
exhaust_cols <- intersect(c(
  "Immunology_Exhausted CD8+ T cells",
  "Immunology_Exhausted progenitors",
  "Immunology_Terminal exhausted",
  "Immunology_Negative ICP (manually curated)",
  "Immunology_CART dysfunction"
), tx_cols)

tcell_eff_cols <- intersect(c(
  "Immunology_CD8+ T cells",
  "Immunology_Cytotoxic cells",
  "Immunology_T cells",
  "Immunology_Effectors",
  "Immunology_Central memory",
  "Immunology_Cytotolytic score",
  "Immunology_TIS"
), tx_cols)

immature_cols <- intersect(c(
  "Cellular_Decomposition_HSC-like",
  "Cellular_Decomposition_Progenitor-like",
  "Cellular_Decomposition_HSC/Prog",
  "Immunology_Stemness"
), tx_cols)

myeloid_mat_cols <- intersect(c(
  "Cellular_Decomposition_GMP-like",
  "Cellular_Decomposition_Promono-like",
  "Cellular_Decomposition_Monocyte-like",
  "Cellular_Decomposition_Myeloid",
  "Cellular_Decomposition_Myeloid-like"
), tx_cols)

# Clean safe column names for tx table
clean_name <- function(x) gsub("[^A-Za-z0-9_]+", "_", x)
tx_clean <- shio_tx
colnames(tx_clean) <- c("ID", paste0("TX_", clean_name(tx_cols)))

shio_domains <- data.frame(
  ID = shio_tx$ID,
  DOM_Aging_Inflam_PC1 = domain_pc1(shio_tx[, aging_cols, drop = FALSE]),
  DOM_CellDecomp_PC1 = domain_pc1(shio_tx[, cell_cols, drop = FALSE]),
  DOM_Immunity_All_PC1 = domain_pc1(shio_tx[, imm_cols, drop = FALSE]),
  DOM_Tcell_Exhaustion = as.numeric(scale(rowMeans(scale(shio_tx[, exhaust_cols, drop = FALSE])))),
  DOM_Tcell_Effector_TIS = as.numeric(scale(rowMeans(scale(shio_tx[, tcell_eff_cols, drop = FALSE])))),
  DOM_Stem_Progenitor = as.numeric(scale(rowMeans(scale(shio_tx[, immature_cols, drop = FALSE])))),
  DOM_Mature_Myeloid = as.numeric(scale(rowMeans(scale(shio_tx[, myeloid_mat_cols, drop = FALSE])))),
  DOM_Stem_minus_Myeloid = as.numeric(scale(
    rowMeans(scale(shio_tx[, immature_cols, drop = FALSE])) -
    rowMeans(scale(shio_tx[, myeloid_mat_cols, drop = FALSE]))
  )),
  DOM_Immunosenescence = as.numeric(scale(shio_tx[["Aging_Immunosenescence"]])),
  DOM_SASP = as.numeric(scale(shio_tx[["Aging_SASP"]])),
  DOM_Senescence = as.numeric(scale(shio_tx[["Aging_Senescence"]])),
  DOM_Proliferation = as.numeric(scale(shio_tx[["Immunology_Proliferation"]])),
  DOM_IED172 = as.numeric(scale(shio_tx[["Immunology_IED172 (RNA-seq)"]])),
  stringsAsFactors = FALSE
)

shio_mm <- merge(shio_ipssm, shio_domains, by = "ID", sort = FALSE)
shio_mm <- merge(shio_mm, te_df, by = "ID", sort = FALSE)
shio_mm <- merge(shio_mm, tx_clean, by = "ID", sort = FALSE)

write.csv(shio_mm, file.path(out_dir, "shiozawa_bmmnc94_multimodal.csv"), row.names = FALSE)
cat(sprintf("  Saved shiozawa_bmmnc94_multimodal.csv: N=%d, cols=%d (pure_mds=%d, non_overlap=%d, pure_non_ov=%d)\n",
            nrow(shio_mm), ncol(shio_mm),
            sum(shio_mm$is_pure_mds == 1),
            sum(shio_mm$is_ipssm_overlap == 0),
            sum(shio_mm$is_pure_mds == 1 & shio_mm$is_ipssm_overlap == 0)))

# ==============================================================================
# 2. GERSTUNG 2015 (GSE58831 x GSE19429, n=91 sequenced MDS with 20,834 genes)
# ==============================================================================
cat("\n=== 2. Building Gerstung 2015 x GSE19429 (n=91) multimodal table ===\n")
gerst_ipssm <- read.csv("data/processed/ipssm_scored/gerstung_124_ipssm_scored.csv", stringsAsFactors = FALSE)
expr19429 <- as.matrix(readRDS("data/raw/github/Karimi-Lab__MDS_MOFA/Data/GSE19429_exprs.rds"))
gsm19429 <- read.csv("data/raw/geo/GSE19429_gsm_metadata.csv", stringsAsFactors = FALSE)

# Map GSM sample accessions -> MDS### cohort IDs using gsm19429$title ("MDS patient 1" -> "MDS###")
gsm_to_mds <- setNames(rep(NA_character_, nrow(gsm19429)), gsm19429$gsm_id)
for (i in seq_len(nrow(gsm19429))) {
  ttl <- gsm19429$title[i]
  m <- regmatches(ttl, regexec("MDS patient\\s+(\\d+)", ttl))[[1]]
  if (length(m) == 2) {
    gsm_to_mds[i] <- sprintf("MDS%03d", as.integer(m[2]))
  }
}
# Rename expr columns where mapped
col_mds <- gsm_to_mds[colnames(expr19429)]
keep_cols <- !is.na(col_mds)
expr_mds <- expr19429[, keep_cols, drop = FALSE]
colnames(expr_mds) <- col_mds[keep_cols]

# Verify alignment with Gerstung 124
matched_mds_ids <- intersect(gerst_ipssm$MDS_ID, colnames(expr_mds))
cat(sprintf("  Exact matched Gerstung sequenced MDS in GSE19429_exprs.rds: n=%d\n", length(matched_mds_ids)))

# Load Karimi precomputed 6 singscores for GSE19429 (MDS### cohort IDs)
e_ss <- new.env()
load("data/raw/github/Karimi-Lab__MDS_MOFA/Data/GSE19429_singscores_df.Rda", envir = e_ss)
ss19429 <- as.data.frame(t(e_ss$singscore_df))
ss19429$MDS_ID <- rownames(ss19429)
colnames(ss19429) <- c(paste0("KARIMI_SS_", clean_name(setdiff(colnames(ss19429), "MDS_ID"))), "MDS_ID")

# Subset expression matrix to ALL 183 MDS patients (compute sample-wise rank scores; LSC17 uses fixed external Nature 2016 weights!)
expr_91 <- expr_mds[, matched_mds_ids, drop = FALSE]

# (A) Fixed-weight LSC17 score (Ng et al., Nature 2016, exact published regression coefficients!)
lsc17_weights <- c(
  DNMT3B = 0.0874, ZBTB46 = -0.0347, NYNRIN = 0.00865, ARHGAP22 = -0.0138,
  LAPTM4B = 0.00582, MMRN1 = 0.0258, DPYSL3 = 0.0284, KIAA0125 = 0.0196,
  CDK6 = -0.0704, CPXM1 = -0.0258, SOCS2 = 0.0271, SMIM24 = -0.0226,
  EMP1 = 0.0146, NGFRAP1 = 0.0465, CD34 = 0.0338, AKR1C3 = -0.0402,
  GPR56 = 0.0501
)
# Check alias genes if needed (KIAA0125=FAM30A, NGFRAP1=BEX3, GPR56=ADGRG1, SMIM24=C19orf77)
alias_map <- list(KIAA0125 = c("KIAA0125", "FAM30A"), NGFRAP1 = c("NGFRAP1", "BEX3"), GPR56 = c("GPR56", "ADGRG1"), SMIM24 = c("SMIM24", "C19orf77"))
lsc17_score <- rep(0, ncol(expr_91))
lsc17_found <- c()
for (g in names(lsc17_weights)) {
  cands <- if (g %in% names(alias_map)) alias_map[[g]] else g
  hit <- intersect(cands, rownames(expr_91))
  if (length(hit) >= 1) {
    lsc17_score <- lsc17_score + lsc17_weights[[g]] * as.numeric(expr_91[hit[1], ])
    lsc17_found <- c(lsc17_found, hit[1])
  }
}
cat(sprintf("  LSC17 fixed-weight genes matched: %d/17 (%s)\n", length(lsc17_found), paste(lsc17_found, collapse = ", ")))

# (B) External literature biological gene-set rank scores (sample-wise, zero cross-sample leakage!)
gene_sets <- list(
  SIG_EMK_Erythroid_Mega = c("GATA1", "KLF1", "EPOR", "HBB", "HBA1", "HBA2", "GYPA", "GYPB", "ALAS2", "TFR2", "ANK1", "SPTA1", "PF4", "PPBP", "ITGA2B", "GP1BA", "VWF", "MPL", "TAL1", "NFE2"),
  SIG_IMP_Immature_Stem = c("CD34", "HLF", "MECOM", "HOXA9", "HOXA10", "MEIS1", "PROM1", "HOPX", "SOCS2", "MLLT3", "ERG", "GATA2", "FLT3", "KIT", "SPINK2", "CRHBP", "NPR3", "AVP", "MPO", "ELANE", "AZU1", "PRTN3"),
  SIG_Myeloid_GMP = c("MPO", "ELANE", "AZU1", "PRTN3", "CTSG", "CSF3R", "CEBPA", "CEBPE", "S100A8", "S100A9", "LYZ", "VCAN", "CD14", "FCGR3A", "CSF1R", "ITGAM"),
  SIG_Proliferation_CellCycle = c("MKI67", "TOP2A", "CDK1", "CCNB1", "CCNB2", "CCNA2", "BIRC5", "AURKA", "AURKB", "PCNA", "MCM2", "MCM6", "BUB1", "NDC80", "TYMS", "RRM2"),
  SIG_IFN_AntigenPres = c("IFIT1", "IFIT2", "IFIT3", "IFI44", "IFI44L", "ISG15", "MX1", "MX2", "OAS1", "OAS2", "STAT1", "IRF7", "IRF9", "B2M", "HLA-A", "HLA-B", "HLA-C", "HLA-DRA", "HLA-DRB1", "TAP1", "PSMB8", "PSMB9"),
  SIG_Inflam_NFkB_SASP = c("IL1B", "IL6", "TNF", "CXCL8", "CCL2", "CCL3", "CCL4", "CXCL1", "CXCL2", "NFKB1", "NFKBIA", "TNFAIP3", "PTGS2", "CDKN1A", "CDKN2A", "MMP9", "ICAM1"),
  SIG_Immune_Checkpoint_Exhaust = c("PDCD1", "CD274", "PDCD1LG2", "HAVCR2", "LAG3", "TIGIT", "CTLA4", "TOX", "ENTPD1", "LAYN", "GZMK", "CD8A", "CD8B", "CD3D", "CD3E", "PRF1", "GZMB"),
  SIG_Hypoxia_Glycolysis = c("VEGFA", "SLC2A1", "LDHA", "HK2", "PFKFB3", "ENO1", "PGK1", "PKM", "ALDOA", "BNIP3", "PDK1", "NDRG1", "HIF1A", "CA9", "ADM"),
  SIG_OxPhos_Mito = c("NDUFA4", "NDUFB8", "SDHB", "UQCRC2", "COX4I1", "COX5A", "ATP5F1A", "ATP5F1B", "CYCS", "CS", "IDH3A", "MDH2", "VDAC1", "TOMM20"),
  SIG_DNA_Damage_TP53 = c("CDKN1A", "MDM2", "BAX", "BBC3", "GADD45A", "DDB2", "RRM2B", "TIGAR", "SESN1", "TP53I3", "ZMAT3", "FAS", "PPM1D")
)

sig_df <- data.frame(
  MDS_ID = matched_mds_ids,
  SIG_LSC17_fixed = as.numeric(scale(lsc17_score)),
  stringsAsFactors = FALSE
)
for (sn in names(gene_sets)) {
  res <- rank_ss_score(expr_91, gene_sets[[sn]])
  cat(sprintf("  %s: matched %d/%d genes\n", sn, res$n_found, length(gene_sets[[sn]])))
  sig_df[[sn]] <- as.numeric(scale(res$score))
}
# Shiozawa-style IMP minus EMK axis (higher = more immature/high-risk progenitor state, lower = erythroid/megakaryocytic)
sig_df$SIG_IMP_minus_EMK <- as.numeric(scale(sig_df$SIG_IMP_Immature_Stem - sig_df$SIG_EMK_Erythroid_Mega))

# Merge with Gerstung IPSS-M scored table & Karimi singscores
gerst_91 <- gerst_ipssm[gerst_ipssm$MDS_ID %in% matched_mds_ids, , drop = FALSE]
gerst_91 <- merge(gerst_91, sig_df, by = "MDS_ID", sort = FALSE)
gerst_91 <- merge(gerst_91, ss19429, by = "MDS_ID", sort = FALSE)

# Unsupervised Karimi Aging/Inflam PC1 on Gerstung 91
kss_cols <- grep("^KARIMI_SS_", colnames(gerst_91), value = TRUE)
gerst_91$DOM_Karimi_Aging_PC1 <- domain_pc1(gerst_91[, kss_cols, drop = FALSE])

write.csv(gerst_91, file.path(out_dir, "gerstung_gse19429_91_multimodal.csv"), row.names = FALSE)
cat(sprintf("  Saved gerstung_gse19429_91_multimodal.csv: N=%d, cols=%d (pure_mds=%d, non_overlap=%d, pure_non_ov=%d)\n",
            nrow(gerst_91), ncol(gerst_91),
            sum(gerst_91$is_pure_mds == 1),
            sum(gerst_91$is_ipssm_overlap == 0),
            sum(gerst_91$is_pure_mds == 1 & gerst_91$is_ipssm_overlap == 0)))
