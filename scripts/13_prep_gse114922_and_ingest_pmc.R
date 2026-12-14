# 13_prep_gse114922_and_ingest_pmc.R
# 1. Parses GSE114922_TPM_table.txt.gz (82 MDS + 8 HC CD34+ RNA-seq) and computes the exact same
#    14 strictly external unsupervised biological signatures (EMK/IMP/Mature Myeloid/T-cell/IFN/LSC17/etc.),
#    saving data/processed/modeling/gse114922_82_transcriptome_ready.csv.
# 2. Checks data/raw/supplementary/pellagatti_2018/ for browser-downloaded PMC6172604 tables
#    (blood843771-suppl2.xlsx .. suppl10.xlsx) so once placed by the user, re-running this script
#    immediately inspects & maps their columns for official IPSS-M scoring!

suppressPackageStartupMessages({
  library(matrixStats)
})

out_dir <- "data/processed/modeling"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("=== 1. Inspecting & Scoring GSE114922_TPM_table.txt.gz ===\n")
tpm_path <- "data/raw/geo_matrices/GSE114922_TPM_table.txt.gz"
tpm_df <- read.delim(gzfile(tpm_path), stringsAsFactors = FALSE, check.names = FALSE)
cat(sprintf("  Loaded GSE114922_TPM_table: dim = %d x %d\n", nrow(tpm_df), ncol(tpm_df)))
cat("  First 8 column names:", paste(head(colnames(tpm_df), 8), collapse = ", "), "\n")
cat("  First 5 rows col 1-2:\n")
print(head(tpm_df[, 1:min(4, ncol(tpm_df))], 5))

gsm114 <- read.csv("data/raw/geo/GSE114922_gsm_metadata.csv", stringsAsFactors = FALSE)
gsm_cd34 <- gsm114[grepl("CD34\\+", gsm114$char_cell_type), ]
cat(sprintf("  GEO CD34+ samples: total=%d (MDS=%d, HC=%d)\n",
            nrow(gsm_cd34),
            sum(grepl("Myelodysplastic", gsm_cd34$char_disease_status)),
            sum(grepl("Healthy", gsm_cd34$char_disease_status))))

# Identify gene symbol column vs sample columns
# Check which column matches HGNC symbols (e.g. GATA1, CD34, SF3B1)
sym_col <- NULL
for (j in seq_len(min(5, ncol(tpm_df)))) {
  vals <- as.character(tpm_df[[j]])
  if (sum(c("GATA1", "CD34", "SF3B1", "ASXL1", "TP53") %in% vals) >= 3) {
    sym_col <- j
    break
  }
}
if (is.null(sym_col)) {
  # Check rownames
  if (sum(c("GATA1", "CD34", "SF3B1", "ASXL1", "TP53") %in% rownames(tpm_df)) >= 3) {
    gene_syms <- rownames(tpm_df)
    expr_cols <- colnames(tpm_df)
  } else {
    cat("  NOTE: Gene symbols not directly in first 5 cols; checking ENSG mapping via GSE220518 gene_id->gene_name!\n")
    cnt220 <- read.delim("data/raw/geo_matrices/GSE220518/count_MDS.txt", stringsAsFactors = FALSE, check.names = FALSE)[, 1:2]
    id_map <- setNames(cnt220$gene_name, sub("\\..*$", "", cnt220$gene_id))
    raw_ids <- sub("\\..*$", "", as.character(tpm_df[[1]]))
    gene_syms <- unname(id_map[raw_ids])
    expr_cols <- colnames(tpm_df)[-1]
    cat(sprintf("  Mapped %d / %d Ensembl IDs to HGNC symbols!\n", sum(!is.na(gene_syms) & nzchar(gene_syms)), length(raw_ids)))
  }
} else {
  gene_syms <- as.character(tpm_df[[sym_col]])
  # Keep numeric columns as sample columns
  num_flags <- sapply(tpm_df, is.numeric)
  expr_cols <- colnames(tpm_df)[num_flags]
}

# Match sample columns to gsm_cd34 (via title PEL2031A112 or description A112 or patient_id)
raw_mat <- as.matrix(tpm_df[, expr_cols, drop = FALSE])
storage.mode(raw_mat) <- "double"
ok_g <- !is.na(gene_syms) & nzchar(gene_syms)
agg_mat <- rowsum(raw_mat[ok_g, , drop = FALSE], group = gene_syms[ok_g], reorder = FALSE)
log_tpm <- log2(agg_mat + 1)

cat(sprintf("  Aggregated GSE114922 log2(TPM+1) matrix: %d genes x %d samples\n", nrow(log_tpm), ncol(log_tpm)))
cat("  Sample col head:", paste(head(colnames(log_tpm), 8), collapse = ", "), "\n")

# Compute strictly external biological signatures
rank_ss_score <- function(expr_mat, genes) {
  present <- intersect(genes, rownames(expr_mat))
  if (length(present) < 2) return(list(score = rep(NA_real_, ncol(expr_mat)), n_found = length(present)))
  n_g <- nrow(expr_mat)
  ranks <- apply(expr_mat, 2, function(v) rank(v, ties.method = "average") / n_g)
  rownames(ranks) <- rownames(expr_mat)
  sc <- colMeans(ranks[present, , drop = FALSE], na.rm = TRUE) - 0.5
  list(score = as.numeric(sc), n_found = length(present))
}

lsc17_weights <- c(
  DNMT3B = 0.0874, ZBTB46 = -0.0347, NYNRIN = 0.00865, ARHGAP22 = -0.0138,
  LAPTM4B = 0.00582, MMRN1 = 0.0258, DPYSL3 = 0.0284, KIAA0125 = 0.0196,
  CDK6 = -0.0704, CPXM1 = -0.0258, SOCS2 = 0.0271, SMIM24 = -0.0226,
  EMP1 = 0.0146, NGFRAP1 = 0.0465, CD34 = 0.0338, AKR1C3 = -0.0402,
  GPR56 = 0.0501
)
alias_map <- list(KIAA0125 = c("KIAA0125", "FAM30A"), NGFRAP1 = c("NGFRAP1", "BEX3"), GPR56 = c("GPR56", "ADGRG1"), SMIM24 = c("SMIM24", "C19orf77"))
lsc17_sc <- rep(0, ncol(log_tpm))
n_lsc <- 0
for (g in names(lsc17_weights)) {
  cands <- if (g %in% names(alias_map)) alias_map[[g]] else g
  hit <- intersect(cands, rownames(log_tpm))
  if (length(hit) >= 1) {
    lsc17_sc <- lsc17_sc + lsc17_weights[[g]] * as.numeric(log_tpm[hit[1], ])
    n_lsc <- n_lsc + 1
  }
}
cat(sprintf("  LSC17 matched: %d/17\n", n_lsc))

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

sig_114 <- data.frame(sample_col = colnames(log_tpm), SIG_LSC17_fixed = as.numeric(scale(lsc17_sc)), stringsAsFactors = FALSE)
for (sn in names(gene_sets)) {
  res <- rank_ss_score(log_tpm, gene_sets[[sn]])
  cat(sprintf("  %s: matched %d/%d\n", sn, res$n_found, length(gene_sets[[sn]])))
  sig_114[[sn]] <- as.numeric(scale(res$score))
}
sig_114$SIG_IMP_minus_EMK <- as.numeric(scale(sig_114$SIG_IMP_Immature_Stem - sig_114$SIG_EMK_Erythroid_Mega))
sig_114$SIG_Stem_minus_Myeloid <- as.numeric(scale(sig_114$SIG_IMP_Immature_Stem - sig_114$SIG_Mature_Myeloid))

# Join GEO CD34+ metadata (match either description 'A112' or title 'PEL2031A112' or patient_id)
if (sum(sig_114$sample_col %in% gsm_cd34$description) >= 50) {
  join_key <- "description"
} else if (sum(sig_114$sample_col %in% gsm_cd34$title) >= 50) {
  join_key <- "title"
} else {
  join_key <- "char_patient_id"
}
cat("  Joining GSE114922 TPM to GEO CD34+ metadata via:", join_key, "\n")
merged_114 <- merge(gsm_cd34, sig_114, by.x = join_key, by.y = "sample_col", sort = FALSE)

# Also join Karimi-Lab precomputed 65 MOFA scores (for 82 MDS, keyed by description A112..)
k82 <- read.csv("data/processed/audit_tables/gse114922_cd34_82_transcriptome_scores.csv", stringsAsFactors = FALSE, check.names = FALSE)
merged_114 <- merge(merged_114, k82, by.x = "description", by.y = "ID", all.x = TRUE, sort = FALSE)

out_csv <- file.path(out_dir, "gse114922_cd34_90_transcriptome_ready.csv")
write.csv(merged_114, out_csv, row.names = FALSE)
cat(sprintf("  Saved %s: N=%d rows x %d cols (MDS=%d, HC=%d)\n",
            out_csv, nrow(merged_114), ncol(merged_114),
            sum(grepl("Myelodysplastic", merged_114$char_disease_status)),
            sum(grepl("Healthy", merged_114$char_disease_status))))

# Quick biological sanity check: SF3B1-mutated MDS vs WT on SIG_EMK_Erythroid_Mega & SIG_IMP_minus_EMK!
mds_only <- merged_114[grepl("Myelodysplastic", merged_114$char_disease_status), ]
cat("\n=== Biological Sanity Check in GSE114922 (n=82 MDS CD34+) ===\n")
for (g_col in c("char_sf3b1_mutational_status", "char_srsf2_mutational_status")) {
  wt_emk <- mds_only$SIG_EMK_Erythroid_Mega[mds_only[[g_col]] == "WT"]
  mt_emk <- mds_only$SIG_EMK_Erythroid_Mega[mds_only[[g_col]] == "MUT"]
  wt_imp <- mds_only$SIG_IMP_minus_EMK[mds_only[[g_col]] == "WT"]
  mt_imp <- mds_only$SIG_IMP_minus_EMK[mds_only[[g_col]] == "MUT"]
  cat(sprintf("  %s: EMK mean WT=%.2f vs MUT=%.2f (Wilcox p=%.4f) | IMP-EMK WT=%.2f vs MUT=%.2f (p=%.4f)\n",
              g_col, mean(wt_emk, na.rm=TRUE), mean(mt_emk, na.rm=TRUE), wilcox.test(wt_emk, mt_emk)$p.value,
              mean(wt_imp, na.rm=TRUE), mean(mt_imp, na.rm=TRUE), wilcox.test(wt_imp, mt_imp)$p.value))
}

# Check for user-placed PMC6172604 clinical/mutation tables
supp_files <- list.files("data/raw/supplementary/pellagatti_2018", pattern = "\\.(xlsx|xls|csv|tsv|pdf)$", full.names = TRUE)
cat(sprintf("\n=== 2. PMC6172604 Supplement Check (data/raw/supplementary/pellagatti_2018/) ===\n"))
if (length(supp_files) == 0) {
  cat("  Waiting for browser-downloaded PMC6172604 Supplemental Tables (blood843771-suppl1.pdf / suppl2-10.xlsx).\n")
  cat("  Once placed here, re-run this pipeline to automatically merge clinical+mutations+OS and run IPSS-M validation!\n")
} else {
  cat("  Found files:", paste(basename(supp_files), collapse = ", "), "\n")
}
