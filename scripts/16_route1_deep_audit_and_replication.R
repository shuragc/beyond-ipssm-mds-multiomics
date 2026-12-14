# 16_route1_deep_audit_and_replication.R
# Local reproducible Route 1 deep analyses:
#   1. Computational Proof of GEO Compartment Misannotation:
#      GSE220518 (mislabeled CD34+ on GEO GSM, actual BMMNC, n=192) vs
#      GSE114922 (true sorted CD34+ RNA-seq, n=90) across canonical HSPC vs mature
#      myeloid/T-cell lineage markers (exact Ensembl ID match, scale-invariant within-sample rank %).
#   2. Cross-cohort Genotype-to-Axis Biological Coupling in GSE114922 (n=90) & GSE220518 (n=169).
#   3. 4th Strictly Non-Overlapping External Survival Replication:
#      GSE19429 MDS patients NOT in GSE58831 (n~67 independent CD34+ MDS with OS),
#      plus quantitative Trap-1 leakage audit (All vs Overlap vs Non-Overlapping).
#   4. Prespecified Epigenetic-Silencing / Viral-Mimicry transcriptional probe in GSE220518 (n=169).

suppressPackageStartupMessages({
  library(survival)
  library(data.table)
  library(glmnet)
})

set.seed(20261214)
out_dir <- "results/route1_synthesis"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ==============================================================================
# PART 1: COMPUTATIONAL PROOF OF GSE220518 COMPARTMENT MISANNOTATION (vs GSE114922)
# ==============================================================================
cat("=== PART 1: Computational Proof of GSE220518 (BMMNC) vs GSE114922 (True CD34+) ===\n")
c220 <- fread("data/raw/geo_matrices/GSE220518/count_MDS.txt", data.table = FALSE)
# Columns: gene_id, gene_name, UPN...
gmap <- setNames(c220$gene_name, c220$gene_id)
mat220 <- as.matrix(c220[, -(1:2), drop = FALSE])
rownames(mat220) <- c220$gene_id
storage.mode(mat220) <- "numeric"
# CPM normalize GSE220518
lib220 <- colSums(mat220, na.rm = TRUE)
cpm220 <- sweep(mat220, 2, lib220 / 1e6, "/")
log220 <- log2(cpm220 + 1)

t114 <- fread("data/raw/geo_matrices/GSE114922_TPM_table.txt.gz", data.table = FALSE)
mat114 <- as.matrix(t114[, -1, drop = FALSE])
rownames(mat114) <- t114[[1]]
storage.mode(mat114) <- "numeric"
log114 <- log2(mat114 + 1)

common_ens <- intersect(rownames(log220), rownames(log114))
cat(sprintf("Common Ensembl IDs between GSE220518 (n=%d) and GSE114922 (n=%d): %d\n",
            ncol(log220), ncol(log114), length(common_ens)))

# Restrict both to identical gene universe & compute scale-invariant within-sample rank percentiles (0-100%)
m220_c <- log220[common_ens, , drop = FALSE]
m114_c <- log114[common_ens, , drop = FALSE]
pct220 <- apply(m220_c, 2, function(v) 100 * rank(v, ties.method = "average") / length(v))
pct114 <- apply(m114_c, 2, function(v) 100 * rank(v, ties.method = "average") / length(v))
rownames(pct220) <- common_ens
rownames(pct114) <- common_ens

markers <- data.frame(
  gene = c("CD34", "HLF", "AVP", "MECOM", "MLLT3", "PROM1", "KIT",
           "CD3D", "CD3E", "CD8A", "NKG7", "GNLY", "LYZ", "S100A8", "S100A9", "FCGR3B"),
  compartment = c(rep("HSPC / CD34+ Stem-Progenitor", 7),
                  rep("Mature T / NK Cell", 5),
                  rep("Mature Myeloid / Granulocyte", 4)),
  stringsAsFactors = FALSE
)

# Map gene symbols to common Ensembl IDs (pick highest mean expression if duplicate)
sym_to_ens <- function(sym) {
  hits <- intersect(names(gmap)[gmap == sym], common_ens)
  if (length(hits) == 0) return(NA_character_)
  if (length(hits) == 1) return(hits)
  hits[which.max(rowMeans(m220_c[hits, , drop = FALSE]) + rowMeans(m114_c[hits, , drop = FALSE]))]
}
markers$ensembl_id <- sapply(markers$gene, sym_to_ens)
markers <- markers[!is.na(markers$ensembl_id), ]

comp_rows <- lapply(seq_len(nrow(markers)), function(i) {
  eid <- markers$ensembl_id[i]
  v114 <- as.numeric(pct114[eid, ])
  v220 <- as.numeric(pct220[eid, ])
  e114 <- as.numeric(m114_c[eid, ])
  e220 <- as.numeric(m220_c[eid, ])
  wt <- wilcox.test(v220, v114)
  data.frame(
    gene = markers$gene[i],
    ensembl_id = eid,
    compartment = markers$compartment[i],
    GSE114922_CD34_pct_med = round(median(v114), 2),
    GSE114922_CD34_log2TPM_med = round(median(e114), 2),
    GSE220518_BMMNC_pct_med = round(median(v220), 2),
    GSE220518_BMMNC_log2CPM_med = round(median(e220), 2),
    delta_pct_BMMNC_minus_CD34 = round(median(v220) - median(v114), 2),
    wilcox_p = signif(wt$p.value, 3),
    stringsAsFactors = FALSE
  )
})
comp_df <- do.call(rbind, comp_rows)
print(comp_df)
write.csv(comp_df, file.path(out_dir, "06_compartment_misannotation_proof.csv"), row.names = FALSE)

# Also save per-sample composite HSPC_pct vs MatureImmune_pct for plotting Fig 2A
hspc_eids <- markers$ensembl_id[markers$compartment == "HSPC / CD34+ Stem-Progenitor"]
imm_eids  <- markers$ensembl_id[markers$compartment != "HSPC / CD34+ Stem-Progenitor"]
samp_comp <- rbind(
  data.frame(sample_id = colnames(pct114), cohort = "GSE114922 (True CD34+ RNA-seq, n=90)",
             HSPC_rank_pct = colMeans(pct114[hspc_eids, , drop = FALSE]),
             MatureImmune_rank_pct = colMeans(pct114[imm_eids, , drop = FALSE]),
             CD34_pct = as.numeric(pct114[markers$ensembl_id[markers$gene == "CD34"], ]),
             S100A9_pct = as.numeric(pct114[markers$ensembl_id[markers$gene == "S100A9"], ]),
             CD3E_pct = as.numeric(pct114[markers$ensembl_id[markers$gene == "CD3E"], ]),
             stringsAsFactors = FALSE),
  data.frame(sample_id = colnames(pct220), cohort = "GSE220518 (GEO-mislabeled CD34+, True BMMNC, n=192)",
             HSPC_rank_pct = colMeans(pct220[hspc_eids, , drop = FALSE]),
             MatureImmune_rank_pct = colMeans(pct220[imm_eids, , drop = FALSE]),
             CD34_pct = as.numeric(pct220[markers$ensembl_id[markers$gene == "CD34"], ]),
             S100A9_pct = as.numeric(pct220[markers$ensembl_id[markers$gene == "S100A9"], ]),
             CD3E_pct = as.numeric(pct220[markers$ensembl_id[markers$gene == "CD3E"], ]),
             stringsAsFactors = FALSE)
)
write.csv(samp_comp, file.path(out_dir, "06b_compartment_sample_scores.csv"), row.names = FALSE)

# ==============================================================================
# PART 2: GENOTYPE-TO-AXIS BIOLOGICAL COUPLING (GSE114922 n=90 & GSE220518 n=169)
# ==============================================================================
cat("\n=== PART 2: Genotype-to-Axis Biological Sanity Coupling ===\n")
g114 <- read.csv("data/processed/modeling/gse114922_cd34_90_transcriptome_ready.csv", stringsAsFactors = FALSE)
g114_mds <- g114[grepl("Myelodysplastic", g114$char_disease_status, ignore.case = TRUE), ]
g114_ctrl <- g114[!grepl("Myelodysplastic", g114$char_disease_status, ignore.case = TRUE), ]
cat(sprintf("GSE114922: MDS=%d, Controls=%d\n", nrow(g114_mds), nrow(g114_ctrl)))

geno_rows <- list()
check_grp <- function(df, grp_vec, g_lbl, cohort_lbl, vars) {
  for (v in vars) {
    if (!v %in% colnames(df)) next
    x1 <- df[[v]][grp_vec == 1]; x0 <- df[[v]][grp_vec == 0]
    x1 <- x1[is.finite(x1)]; x0 <- x0[is.finite(x0)]
    if (length(x1) < 3 || length(x0) < 3) next
    wt <- wilcox.test(x1, x0)
    geno_rows[[length(geno_rows) + 1]] <<- data.frame(
      cohort = cohort_lbl, group = g_lbl, n_pos = length(x1), n_neg = length(x0),
      axis = v, med_pos = round(median(x1), 3), med_neg = round(median(x0), 3),
      diff_med = round(median(x1) - median(x0), 3), wilcox_p = signif(wt$p.value, 3),
      stringsAsFactors = FALSE
    )
  }
}

vars114 <- c("SIG_EMK_Erythroid_Mega", "SIG_IMP_Immature_Stem", "SIG_IMP_minus_EMK", "SIG_IFN_AntigenPres", "SIG_LSC17_fixed")
check_grp(g114, as.integer(grepl("Myelodysplastic", g114$char_disease_status, ignore.case = TRUE)), "MDS vs HealthyCtrl", "GSE114922_CD34 (n=90)", vars114)
check_grp(g114_mds, as.integer(grepl("mut", g114_mds$char_sf3b1_mutational_status, ignore.case = TRUE)), "SF3B1_mut", "GSE114922_CD34_MDS (n=82)", vars114)
check_grp(g114_mds, as.integer(grepl("mut", g114_mds$char_srsf2_mutational_status, ignore.case = TRUE)), "SRSF2_mut", "GSE114922_CD34_MDS (n=82)", vars114)
check_grp(g114_mds, as.integer(grepl("mut", g114_mds$char_u2af1_mutational_status, ignore.case = TRUE)), "U2AF1_mut", "GSE114922_CD34_MDS (n=82)", vars114)

triage <- read.csv("results/triage_gse220518_validation/gse220518_169_multimodal.csv", stringsAsFactors = FALSE)
vars220 <- c("SIG_EMK_Erythroid_Mega", "SIG_IMP_Immature_Stem", "SIG_IMP_minus_EMK", "SIG_Tcell_Effector_TIS", "SIG_LSC17_fixed")
check_grp(triage, triage$m_SF3B1, "SF3B1_mut", "TRIAGE_GSE220518_BMMNC (n=169)", vars220)
check_grp(triage, triage$m_SRSF2, "SRSF2_mut", "TRIAGE_GSE220518_BMMNC (n=169)", vars220)
check_grp(triage, triage$m_ASXL1, "ASXL1_mut", "TRIAGE_GSE220518_BMMNC (n=169)", vars220)
check_grp(triage, triage$is_RAEB1, "RAEB-1", "TRIAGE_GSE220518_BMMNC (n=169)", vars220)
check_grp(triage, triage$y_prog, "RapidProg_MDSp", "TRIAGE_GSE220518_BMMNC (n=169)", vars220)

geno_df <- do.call(rbind, geno_rows)
print(geno_df[geno_df$wilcox_p < 0.05, ])
write.csv(geno_df, file.path(out_dir, "07_genotype_transcriptome_coupling.csv"), row.names = FALSE)

# ==============================================================================
# PART 3: 4TH STRICTLY NON-OVERLAPPING SURVIVAL REPLICATION (GSE19429 \ GSE58831)
# ==============================================================================
cat("\n=== PART 3: 4th Independent Replication: GSE19429 Non-Overlapping with GSE58831 ===\n")
expr19429 <- as.matrix(readRDS("data/raw/github/Karimi-Lab__MDS_MOFA/Data/GSE19429_exprs.rds"))
gsm19429 <- read.csv("data/raw/geo/GSE19429_gsm_metadata.csv", stringsAsFactors = FALSE)
gsm58831 <- read.csv("data/raw/geo/GSE58831_gsm_metadata.csv", stringsAsFactors = FALSE)
surv19429 <- read.csv("data/processed/audit_tables/gse19429_survival.csv", stringsAsFactors = FALSE, check.names = FALSE)
colnames(surv19429) <- c("MDS_ID", "status_raw", "days_raw")
surv19429$OS_STATUS <- ifelse(toupper(trimws(surv19429$status_raw)) == "DEAD", 1L,
                       ifelse(toupper(trimws(surv19429$status_raw)) == "ALIVE", 0L, NA_integer_))
surv19429$OS_YEARS <- suppressWarnings(as.numeric(surv19429$days_raw)) / 365.25

# Map GSM -> MDS001..MDS183
gsm_to_mds <- setNames(rep(NA_character_, nrow(gsm19429)), gsm19429$gsm_id)
for (i in seq_len(nrow(gsm19429))) {
  m <- regmatches(gsm19429$title[i], regexec("MDS patient\\s+(\\d+)", gsm19429$title[i]))[[1]]
  if (length(m) == 2) gsm_to_mds[i] <- sprintf("MDS%03d", as.integer(m[2]))
}
col_mds <- gsm_to_mds[colnames(expr19429)]
expr_mds183 <- expr19429[, !is.na(col_mds), drop = FALSE]
colnames(expr_mds183) <- col_mds[!is.na(col_mds)]

# Identify exact overlap with GSE58831 (by MDS_ID in GSE58831 title!)
ids_58831 <- unique(gsm58831$title[grepl("^MDS\\d+", gsm58831$title)])
gerst_91 <- read.csv("data/processed/modeling/gerstung_gse19429_91_multimodal.csv", stringsAsFactors = FALSE)
ids_gerst_all <- unique(c(ids_58831, gerst_91$MDS_ID))

# Sample-wise rank score (identical to script 08)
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
alias_map <- list(KIAA0125 = c("KIAA0125", "FAM30A"), NGFRAP1 = c("NGFRAP1", "BEX3"), GPR56 = c("GPR56", "ADGRG1"), SMIM24 = c("SMIM24", "C19orf77"))
lsc_sc <- rep(0, ncol(expr_mds183))
for (g in names(lsc17_weights)) {
  cands <- if (g %in% names(alias_map)) alias_map[[g]] else g
  hit <- intersect(cands, rownames(expr_mds183))
  if (length(hit) >= 1) lsc_sc <- lsc_sc + lsc17_weights[[g]] * as.numeric(expr_mds183[hit[1], ])
}

emk_genes <- c("GATA1", "KLF1", "EPOR", "HBB", "HBA1", "HBA2", "GYPA", "GYPB", "ALAS2", "TFR2", "ANK1", "SPTA1", "PF4", "PPBP", "ITGA2B", "GP1BA", "VWF", "MPL", "TAL1", "NFE2")
imp_genes <- c("CD34", "HLF", "MECOM", "HOXA9", "HOXA10", "MEIS1", "PROM1", "HOPX", "SOCS2", "MLLT3", "ERG", "GATA2", "FLT3", "KIT", "SPINK2", "CRHBP", "NPR3", "AVP", "MPO", "ELANE", "AZU1", "PRTN3")
ifn_genes <- c("IFIT1", "IFIT2", "IFIT3", "IFI44", "IFI44L", "ISG15", "MX1", "MX2", "OAS1", "OAS2", "STAT1", "IRF7", "IRF9", "B2M", "HLA-A", "HLA-B", "HLA-C", "HLA-DRA", "HLA-DRB1", "TAP1", "PSMB8", "PSMB9")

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
# Add subtype from gsm19429
gsm_sub <- setNames(gsm19429$char_disease_subtype, gsm_to_mds)
df183$subtype <- gsm_sub[df183$MDS_ID]
df183$is_RAEB <- as.integer(grepl("RAEB", df183$subtype, ignore.case = TRUE))

cat(sprintf("GSE19429 total=%d | Overlapping w/ GSE58831=%d | STRICTLY NON-OVERLAPPING=%d (valid OS=%d, deaths=%d)\n",
            nrow(df183), sum(df183$in_GSE58831 == 1), sum(df183$in_GSE58831 == 0),
            sum(df183$in_GSE58831 == 0 & is.finite(df183$OS_YEARS) & df183$OS_YEARS > 0),
            sum(df183$in_GSE58831 == 0 & df183$OS_STATUS == 1, na.rm = TRUE)))

rep_rows <- list()
for (sub_lbl in c("All_GSE19429 (Naive, n=183)", "Overlap_w_GSE58831 (Duplicate, n=116)", "Strictly_NonOverlap_GSE19429 (Independent 4th Cohort, n=67)")) {
  sub <- if (startsWith(sub_lbl, "All_")) df183 else if (startsWith(sub_lbl, "Overlap_")) df183[df183$in_GSE58831 == 1, ] else df183[df183$in_GSE58831 == 0, ]
  sub <- sub[is.finite(sub$OS_YEARS) & sub$OS_YEARS > 0 & is.finite(sub$OS_STATUS), ]
  for (v in c("SIG_EMK_Erythroid_Mega", "SIG_IMP_Immature_Stem", "SIG_IMP_minus_EMK", "SIG_IFN_AntigenPres", "SIG_LSC17_fixed")) {
    x <- as.numeric(scale(sub[[v]]))
    fu <- coxph(Surv(OS_YEARS, OS_STATUS) ~ x, data = sub)
    fa <- coxph(Surv(OS_YEARS, OS_STATUS) ~ is_RAEB + x, data = sub)
    su <- summary(fu); sa <- summary(fa)
    c_val <- concordance(Surv(sub$OS_YEARS, sub$OS_STATUS) ~ I(sign(su$coefficients["x", "coef"]) * x), reverse = TRUE)$concordance
    rep_rows[[length(rep_rows) + 1]] <- data.frame(
      subset = sub_lbl, feature = v, n = nrow(sub), deaths = sum(sub$OS_STATUS == 1),
      uni_HR = round(su$conf.int["x", 1], 3), uni_lo = round(su$conf.int["x", 3], 3), uni_hi = round(su$conf.int["x", 4], 3),
      uni_p = signif(su$coefficients["x", 5], 3),
      adj_RAEB_HR = round(sa$conf.int["x", 1], 3), adj_RAEB_p = signif(sa$coefficients["x", 5], 3),
      C_index = round(c_val, 4), stringsAsFactors = FALSE
    )
  }
}
rep_df <- do.call(rbind, rep_rows)
print(rep_df[rep_df$subset == "Strictly_NonOverlap_GSE19429 (Independent 4th Cohort, n=67)", ])
write.csv(rep_df, file.path(out_dir, "08_gse19429_4th_cohort_nonoverlap_replication.csv"), row.names = FALSE)
write.csv(df183, "data/processed/modeling/gse19429_183_with_overlap_flag.csv", row.names = FALSE)

# ==============================================================================
# PART 4: EPIGENETIC-SILENCING (HUSH/PRC2) & VIRAL-MIMICRY PROBE IN GSE220518
# ==============================================================================
cat("\n=== PART 4: Prespecified Epigenetic/Viral-Mimicry Transcriptional Probe in GSE220518 (n=169) ===\n")
# Map symbol matrix for GSE220518 (deduplicate by highest mean)
keep_sym <- !is.na(c220$gene_name) & nzchar(c220$gene_name)
c220_s <- c220[keep_sym, ]
m_s <- log220[keep_sym, , drop = FALSE]
ord <- order(rowMeans(m_s), decreasing = TRUE)
c220_s <- c220_s[ord, ]; m_s <- m_s[ord, , drop = FALSE]
dedup <- !duplicated(c220_s$gene_name)
expr220_sym <- m_s[dedup, , drop = FALSE]
rownames(expr220_sym) <- c220_s$gene_name[dedup]

# Match to triage 169 UPNs
upn_col <- intersect(c("UPN", "sample_id", "ID"), colnames(triage))[1]
t_upns <- ifelse(grepl("^UPN", triage[[upn_col]]), triage[[upn_col]], paste0("UPN", triage[[upn_col]]))
expr220_169 <- expr220_sym[, t_upns, drop = FALSE]

epi_sets <- list(
  SIG_HUSH_TE_Silencing = c("TRIM28", "SETDB1", "TASOR", "MPHOSPH8", "PPHLN1", "MORC2", "DNMT1", "UHRF1", "DNMT3A", "DNMT3B", "EHMT2", "SUV39H1"),
  SIG_PRC2_Core_Complex = c("EZH2", "EED", "SUZ12", "RBBP4", "RBBP7", "JARID2", "AEBP2", "PHF1", "MTF2", "PHF19"),
  SIG_ViralMimicry_dsRNA = c("DDX58", "IFIH1", "DHX58", "MAVS", "OAS1", "OAS2", "OAS3", "OASL", "MX1", "MX2", "ISG15", "IFIT1", "IFIT2", "IFIT3", "RSAD2", "IRF7", "STAT1", "EIF2AK2")
)

mut_cols <- paste0("m_", c("SF3B1", "SRSF2", "U2AF1", "TET2", "DNMT3A", "ASXL1", "RUNX1", "IDH1", "IDH2", "EZH2"))
epi_rows <- list()
for (sn in names(epi_sets)) {
  sc <- rank_ss_score(expr220_169, epi_sets[[sn]])
  d <- triage; d$x <- as.numeric(scale(sc))
  fu <- glm(y_prog ~ x, data = d, family = binomial())
  f0 <- glm(as.formula(paste("y_prog ~ is_RAEB1 +", paste(mut_cols, collapse = " + "))), data = d, family = binomial())
  f1 <- glm(as.formula(paste("y_prog ~ is_RAEB1 +", paste(mut_cols, collapse = " + "), "+ x")), data = d, family = binomial())
  su <- summary(fu)$coefficients["x", ]; s1 <- summary(f1)$coefficients["x", ]
  epi_rows[[length(epi_rows) + 1]] <- data.frame(
    signature = sn, n_genes = length(intersect(epi_sets[[sn]], rownames(expr220_169))),
    uni_OR = round(exp(su["Estimate"]), 3), uni_p = signif(su["Pr(>|z|)"], 3),
    adj_10Mut_OR = round(exp(s1["Estimate"]), 3),
    adj_10Mut_LRT_p = signif(anova(f0, f1, test = "Chisq")[2, "Pr(>Chi)"], 3),
    stringsAsFactors = FALSE
  )
}
epi_df <- do.call(rbind, epi_rows)
print(epi_df)
write.csv(epi_df, file.path(out_dir, "09_gse220518_epigenetic_viralmimicry_probe.csv"), row.names = FALSE)

# ==============================================================================
# PART 5: TRAP-1 LEAKAGE QUANTITATION (NAIVE ALL vs STRICTLY NON-OVERLAPPING)
# ==============================================================================
cat("\n=== PART 5: Trap-1 Leakage Ablation (All vs Non-Overlapping vs Pure MDS Non-Ov) ===\n")
shio <- read.csv("data/processed/modeling/shiozawa_bmmnc94_multimodal.csv", stringsAsFactors = FALSE)
gerst <- read.csv("data/processed/modeling/gerstung_gse19429_91_multimodal.csv", stringsAsFactors = FALSE)

ab_rows <- list()
add_ab <- function(cohort, subset_lbl, df, tcol, scol, xcol) {
  ok <- is.finite(df[[tcol]]) & is.finite(df[[scol]]) & df[[tcol]] > 0 & is.finite(df$IPSSMscore_mean) & is.finite(df[[xcol]])
  d <- df[ok, ]; d$x <- as.numeric(scale(d[[xcol]]))
  f0 <- coxph(Surv(d[[tcol]], d[[scol]]) ~ IPSSMscore_mean, data = d)
  f1 <- coxph(Surv(d[[tcol]], d[[scol]]) ~ IPSSMscore_mean + x, data = d)
  s1 <- summary(f1)
  c0 <- concordance(Surv(d[[tcol]], d[[scol]]) ~ d$IPSSMscore_mean, reverse = TRUE)$concordance
  c1 <- concordance(Surv(d[[tcol]], d[[scol]]) ~ predict(f1, type = "lp"), reverse = TRUE)$concordance
  ab_rows[[length(ab_rows) + 1]] <<- data.frame(
    cohort = cohort, subset = subset_lbl, endpoint = gsub("_YEARS", "", tcol), feature = xcol,
    n = nrow(d), events = sum(d[[scol]] == 1),
    C_IPSSM = round(c0, 4), C_new_app = round(c1, 4), dC_app = round(c1 - c0, 4),
    adj_HR = round(s1$conf.int["x", 1], 3), LRT_p = signif(anova(f0, f1)[2, 4], 3),
    stringsAsFactors = FALSE
  )
}

add_ab("Shiozawa_BMMNC", "Naive All (w/ IPSSM overlap + non-MDS)", shio, "LFS_YEARS", "LFS_STATUS", "DOM_Mature_Myeloid")
add_ab("Shiozawa_BMMNC", "Non-Overlapping (excl. IPSSMstudy)", shio[shio$is_ipssm_overlap == 0, ], "LFS_YEARS", "LFS_STATUS", "DOM_Mature_Myeloid")
add_ab("Shiozawa_BMMNC", "Pure MDS Non-Overlapping", shio[shio$is_pure_mds == 1 & shio$is_ipssm_overlap == 0, ], "LFS_YEARS", "LFS_STATUS", "DOM_Mature_Myeloid")

add_ab("Shiozawa_BMMNC", "Naive All (w/ IPSSM overlap + non-MDS)", shio, "OS_YEARS", "OS_STATUS", "TE_LTR_log2")
add_ab("Shiozawa_BMMNC", "Non-Overlapping (excl. IPSSMstudy)", shio[shio$is_ipssm_overlap == 0, ], "OS_YEARS", "OS_STATUS", "TE_LTR_log2")
add_ab("Shiozawa_BMMNC", "Pure MDS Non-Overlapping", shio[shio$is_pure_mds == 1 & shio$is_ipssm_overlap == 0, ], "OS_YEARS", "OS_STATUS", "TE_LTR_log2")

add_ab("Gerstung_CD34", "Naive All (w/ IPSSM overlap + non-MDS)", gerst, "LFS_YEARS", "LFS_STATUS", "SIG_EMK_Erythroid_Mega")
add_ab("Gerstung_CD34", "Non-Overlapping (excl. IPSSMstudy)", gerst[gerst$is_ipssm_overlap == 0, ], "LFS_YEARS", "LFS_STATUS", "SIG_EMK_Erythroid_Mega")
add_ab("Gerstung_CD34", "Pure MDS Non-Overlapping", gerst[gerst$is_pure_mds == 1 & gerst$is_ipssm_overlap == 0, ], "LFS_YEARS", "LFS_STATUS", "SIG_EMK_Erythroid_Mega")

ab_df <- do.call(rbind, ab_rows)
print(ab_df)
write.csv(ab_df, file.path(out_dir, "10_trap1_leakage_ablation.csv"), row.names = FALSE)
cat("\nSCRIPT 16 COMPLETED!\n")
