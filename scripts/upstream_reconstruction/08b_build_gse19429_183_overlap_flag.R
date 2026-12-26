#!/usr/bin/env Rscript
# 08b_build_gse19429_183_overlap_flag.R
# Builds data/processed/modeling/gse19429_183_with_overlap_flag.csv from upstream
# Karimi-Lab/MDS_MOFA GSE19429 expression + survival tables and GEO GSM metadata.

suppressPackageStartupMessages(library(survival))

expr19429 <- as.matrix(readRDS("data/raw/github/Karimi-Lab__MDS_MOFA/Data/GSE19429_exprs.rds"))
gsm19429  <- read.csv("data/raw/geo/GSE19429_gsm_metadata.csv", stringsAsFactors = FALSE)
gsm58831  <- read.csv("data/raw/geo/GSE58831_gsm_metadata.csv", stringsAsFactors = FALSE)
surv19429 <- read.csv("data/processed/audit_tables/gse19429_survival.csv", stringsAsFactors = FALSE, check.names = FALSE)
colnames(surv19429) <- c("MDS_ID", "status_raw", "days_raw")
surv19429$OS_STATUS <- ifelse(toupper(trimws(surv19429$status_raw)) == "DEAD", 1L,
                       ifelse(toupper(trimws(surv19429$status_raw)) == "ALIVE", 0L, NA_integer_))
surv19429$OS_YEARS  <- suppressWarnings(as.numeric(surv19429$days_raw)) / 365.25

# Map GSM accessions to MDS### cohort IDs using gsm19429$title
gsm_to_mds <- setNames(rep(NA_character_, nrow(gsm19429)), gsm19429$gsm_id)
for (i in seq_len(nrow(gsm19429))) {
  m <- regmatches(gsm19429$title[i], regexec("MDS patient\\s+(\\d+)", gsm19429$title[i]))[[1]]
  if (length(m) == 2) gsm_to_mds[i] <- sprintf("MDS%03d", as.integer(m[2]))
}
col_mds <- gsm_to_mds[colnames(expr19429)]
expr_mds183 <- expr19429[, !is.na(col_mds), drop = FALSE]
colnames(expr_mds183) <- col_mds[!is.na(col_mds)]

ids_58831 <- unique(gsm58831$title[grepl("^MDS\\d+", gsm58831$title)])
gerst_91  <- read.csv("data/processed/modeling/gerstung_gse19429_91_multimodal.csv", stringsAsFactors = FALSE)
ids_gerst_all <- unique(c(ids_58831, gerst_91$MDS_ID))

rank_ss_score <- function(expr_mat, genes) {
  present <- intersect(genes, rownames(expr_mat))
  n_g <- nrow(expr_mat)
  ranks <- apply(expr_mat, 2, function(v) rank(v, ties.method = "average") / n_g)
  rownames(ranks) <- rownames(expr_mat)
  as.numeric(colMeans(ranks[present, , drop = FALSE], na.rm = TRUE) - 0.5)
}

lsc17_weights <- c(
  DNMT3B = 0.0874, ZBTB46 = -0.0347, NYNRIN = 0.00865, ARHGAP22 = -0.0138,
  LAPTM4B = 0.00582, MMRN1 = 0.0258, DPYSL3 = 0.0284, KIAA0125 = 0.0196,
  CDK6 = -0.0704, CPXM1 = -0.0258, SOCS2 = 0.0271, SMIM24 = -0.0226,
  EMP1 = 0.0146, NGFRAP1 = 0.0465, CD34 = 0.0338, AKR1C3 = -0.0402, GPR56 = 0.0501
)
alias_map <- list(KIAA0125 = c("KIAA0125", "FAM30A"), NGFRAP1 = c("NGFRAP1", "BEX3"),
                  GPR56 = c("GPR56", "ADGRG1"), SMIM24 = c("SMIM24", "C19orf77"))
lsc_sc <- rep(0, ncol(expr_mds183))
for (g in names(lsc17_weights)) {
  cands <- if (g %in% names(alias_map)) alias_map[[g]] else g
  hit <- intersect(cands, rownames(expr_mds183))
  if (length(hit) >= 1) lsc_sc <- lsc_sc + lsc17_weights[[g]] * as.numeric(expr_mds183[hit[1], ])
}

emk_genes <- c("GATA1", "KLF1", "EPOR", "HBB", "HBA1", "HBA2", "GYPA", "GYPB", "ALAS2", "TFR2",
               "ANK1", "SPTA1", "PF4", "PPBP", "ITGA2B", "GP1BA", "VWF", "MPL", "TAL1", "NFE2")
imp_genes <- c("CD34", "HLF", "MECOM", "HOXA9", "HOXA10", "MEIS1", "PROM1", "HOPX", "SOCS2",
               "MLLT3", "ERG", "GATA2", "FLT3", "KIT", "SPINK2", "CRHBP", "NPR3", "AVP",
               "MPO", "ELANE", "AZU1", "PRTN3")
ifn_genes <- c("IFIT1", "IFIT2", "IFIT3", "IFI44", "IFI44L", "ISG15", "MX1", "MX2", "OAS1", "OAS2",
               "STAT1", "IRF7", "IRF9", "B2M", "HLA-A", "HLA-B", "HLA-C", "HLA-DRA", "HLA-DRB1",
               "TAP1", "PSMB8", "PSMB9")

df183 <- data.frame(
  MDS_ID = colnames(expr_mds183),
  in_GSE58831 = as.integer(colnames(expr_mds183) %in% ids_gerst_all),
  SIG_EMK_Erythroid_Mega = rank_ss_score(expr_mds183, emk_genes),
  SIG_IMP_Immature_Stem = rank_ss_score(expr_mds183, imp_genes),
  SIG_IFN_AntigenPres = rank_ss_score(expr_mds183, ifn_genes),
  SIG_LSC17_fixed = lsc_sc,
  stringsAsFactors = FALSE
)
df183$SIG_IMP_minus_EMK <- as.numeric(scale(df183$SIG_IMP_Immature_Stem) - scale(df183$SIG_EMK_Erythroid_Mega))
df183 <- merge(df183, surv19429, by = "MDS_ID", sort = FALSE)
gsm_sub <- setNames(gsm19429$char_disease_subtype, gsm_to_mds)
df183$subtype <- gsm_sub[df183$MDS_ID]
df183$is_RAEB <- as.integer(grepl("RAEB", df183$subtype, ignore.case = TRUE))

dir.create("data/processed/modeling", recursive = TRUE, showWarnings = FALSE)
write.csv(df183, "data/processed/modeling/gse19429_183_with_overlap_flag.csv", row.names = FALSE)
cat(sprintf("Wrote gse19429_183_with_overlap_flag.csv: total=%d, in_GSE58831=%d, non_overlapping=%d\n",
            nrow(df183), sum(df183$in_GSE58831 == 1), sum(df183$in_GSE58831 == 0)))
