# 26b_v2_genotype_and_quadrant_pure_mds.R
# 1. Pure-MDS genotype-to-transcriptome coupling (GSE114922 pure MDS n=78 & TRIAGE pure MDS n=166)
#    using numerically stable two-sided asymptotic Wilcoxon p-values (zero float64 underflow).
# 2. Pure-MDS TRIAGE descriptive 4-quadrant (IMP x TIS, splitting BOTH intermediate quadrants per M10)
#    with explicit interaction test (no synergy overclaim).
# 3. Clean 13_triage_firth_vs_glm.csv by removing invalid Firth_penLRT_p column (per Heinze & Schemper 2002).
# 4. Export exact platform signature gene coverage table (23_signature_gene_coverage.csv) per M12.

suppressPackageStartupMessages({
  library(data.table)
})

out_dir <- "results/v2_reanalysis"
stopifnot(dir.exists(out_dir))

# Numerically stable two-sided Wilcoxon rank-sum test (exact asymptotic Z with ties & continuity correction)
wilcox_stable <- function(x1, x0) {
  x1 <- x1[is.finite(x1)]
  x0 <- x0[is.finite(x0)]
  n1 <- as.numeric(length(x1))
  n0 <- as.numeric(length(x0))
  if (n1 < 3 || n0 < 3) return(NULL)
  all_x <- c(x1, x0)
  rk <- rank(all_x, ties.method = "average")
  W <- sum(rk[seq_len(n1)]) - n1 * (n1 + 1) / 2
  mu <- n1 * n0 / 2
  nt <- table(all_x)
  tie_corr <- sum(as.numeric(nt)^3 - as.numeric(nt)) / (12 * (n1 + n0) * (n1 + n0 - 1))
  sigma <- sqrt((n1 * n0 / 12) * ((n1 + n0 + 1) - 12 * tie_corr / (n1 * n0) * (n1 * n0 / (n1 + n0 + 1)) * 0))
  # Exact standard tie-corrected variance for Mann-Whitney U:
  N <- n1 + n0
  var_U <- (n1 * n0 / 12) * ((N + 1) - sum(as.numeric(nt)^3 - as.numeric(nt)) / (N * (N - 1)))
  sigma <- sqrt(var_U)
  diff_mu <- W - mu
  z <- (diff_mu - sign(diff_mu) * 0.5) / sigma
  log_p <- log(2) + pnorm(-abs(z), log.p = TRUE)
  p_val <- exp(log_p)
  r_rb <- 2 * W / (n1 * n0) - 1
  list(n1 = n1, n0 = n0, med1 = median(x1), med0 = median(x0),
       diff = median(x1) - median(x0), W = W, Z = z, r_rb = r_rb,
       p_val = p_val, p_str = ifelse(p_val < 1e-300, sprintf("1e%.1f", log_p / log(10)), sprintf("%.3e", p_val)))
}

# 1. Pure-MDS Genotype Coupling
cat("=== 1. Pure-MDS Genotype-to-Transcriptome Coupling ===\n")
g114 <- read.csv("data/processed/modeling/gse114922_cd34_90_transcriptome_ready.csv", stringsAsFactors = FALSE)
ov114 <- read.csv(file.path(out_dir, "03_gse114922_overlap_audit.csv"), stringsAsFactors = FALSE)

# Extract A### from title (PEL2031A### -> A###)
g114$short_id <- sub("^PEL\\d+", "", g114$title)
g114 <- merge(g114, ov114[, c("ID", "Subtype", "is_pure_mds_v2")], by.x = "short_id", by.y = "ID", all.x = TRUE, sort = FALSE)
g114_pure <- g114[!is.na(g114$is_pure_mds_v2) & g114$is_pure_mds_v2 == 1, , drop = FALSE]
stopifnot(nrow(g114_pure) == 78)

tr_all <- read.csv(file.path(out_dir, "clean_inputs/triage_gse220518_169_multimodal_v2.csv"), stringsAsFactors = FALSE)
tr_pure <- tr_all[tr_all$is_pure_mds == 1, , drop = FALSE]
stopifnot(nrow(tr_pure) == 166)

geno_rows <- list()
add_test <- function(df, grp, g_lbl, cohort_lbl, vars) {
  for (v in vars) {
    if (!v %in% colnames(df)) next
    res <- wilcox_stable(df[[v]][grp == 1], df[[v]][grp == 0])
    if (is.null(res)) next
    geno_rows[[length(geno_rows) + 1]] <<- data.frame(
      cohort = cohort_lbl,
      group = g_lbl,
      axis = v,
      n_pos = as.integer(res$n1),
      n_neg = as.integer(res$n0),
      med_pos = round(res$med1, 3),
      med_neg = round(res$med0, 3),
      diff_med = round(res$diff, 3),
      Z_stat = round(res$Z, 3),
      rank_biserial_r = round(res$r_rb, 3),
      p_exact_str = res$p_str,
      stringsAsFactors = FALSE
    )
  }
}

vars114 <- c("SIG_EMK_Erythroid_Mega", "SIG_IMP_Immature_Stem", "SIG_IMP_minus_EMK", "SIG_IFN_AntigenPres", "SIG_LSC17_fixed")
add_test(g114_pure, as.integer(grepl("mut", g114_pure$char_sf3b1_mutational_status, ignore.case = TRUE)), "SF3B1_mut", "GSE114922_PureMDS_CD34 (n=78)", vars114)
add_test(g114_pure, as.integer(grepl("mut", g114_pure$char_srsf2_mutational_status, ignore.case = TRUE)), "SRSF2_mut", "GSE114922_PureMDS_CD34 (n=78)", vars114)
add_test(g114_pure, as.integer(grepl("mut", g114_pure$char_u2af1_mutational_status, ignore.case = TRUE)), "U2AF1_mut", "GSE114922_PureMDS_CD34 (n=78)", vars114)

vars220 <- c("SIG_EMK_Erythroid_Mega", "SIG_IMP_Immature_Stem", "SIG_IMP_minus_EMK", "SIG_Tcell_Effector_TIS", "SIG_LSC17_fixed")
add_test(tr_pure, tr_pure$m_SF3B1, "SF3B1_mut", "TRIAGE_PureMDS_BMMNC (n=166)", vars220)
add_test(tr_pure, tr_pure$m_SRSF2, "SRSF2_mut", "TRIAGE_PureMDS_BMMNC (n=166)", vars220)
add_test(tr_pure, tr_pure$m_ASXL1, "ASXL1_mut", "TRIAGE_PureMDS_BMMNC (n=166)", vars220)
add_test(tr_pure, tr_pure$m_RUNX1, "RUNX1_mut", "TRIAGE_PureMDS_BMMNC (n=166)", vars220)
add_test(tr_pure, tr_pure$is_RAEB1, "RAEB-1", "TRIAGE_PureMDS_BMMNC (n=166)", vars220)
add_test(tr_pure, tr_pure$y_prog, "MDSp_Progression", "TRIAGE_PureMDS_BMMNC (n=166)", vars220)

geno_df <- do.call(rbind, geno_rows)
write.csv(geno_df, file.path(out_dir, "09c_genotype_coupling_v2.csv"), row.names = FALSE)
cat(sprintf("  Saved 09c_genotype_coupling_v2.csv (%d rows)\n", nrow(geno_df)))

# 2. TRIAGE Descriptive 4-Quadrant (IMP x TIS, Pure MDS n=166, per M10)
cat("\n=== 2. TRIAGE Pure MDS Descriptive 4-Quadrant (IMP x TIS) ===\n")
med_imp <- median(tr_pure$SIG_IMP_Immature_Stem, na.rm = TRUE)
med_tis <- median(tr_pure$SIG_Tcell_Effector_TIS, na.rm = TRUE)
tr_pure$imp_hi <- ifelse(tr_pure$SIG_IMP_Immature_Stem >= med_imp, 1L, 0L)
tr_pure$tis_lo <- ifelse(tr_pure$SIG_Tcell_Effector_TIS < med_tis, 1L, 0L)
tr_pure$quadrant <- ifelse(tr_pure$imp_hi == 0 & tr_pure$tis_lo == 0, "Q1_LowIMP_HighTIS",
                    ifelse(tr_pure$imp_hi == 1 & tr_pure$tis_lo == 0, "Q2_HighIMP_HighTIS",
                    ifelse(tr_pure$imp_hi == 0 & tr_pure$tis_lo == 1, "Q3_LowIMP_LowTIS",
                           "Q4_HighIMP_LowTIS")))

q_order <- c("Q1_LowIMP_HighTIS", "Q2_HighIMP_HighTIS", "Q3_LowIMP_LowTIS", "Q4_HighIMP_LowTIS")
q_rows <- lapply(q_order, function(q) {
  sub <- tr_pure[tr_pure$quadrant == q, , drop = FALSE]
  n_q <- nrow(sub)
  ev_q <- sum(sub$y_prog == 1)
  ci <- prop.test(ev_q, n_q)$conf.int
  data.frame(
    quadrant = q,
    n = n_q,
    mdsp_events = ev_q,
    mdsp_pct = round(100 * ev_q / n_q, 1),
    ci_lo_pct = round(100 * ci[1], 1),
    ci_hi_pct = round(100 * ci[2], 1),
    raeb1_n = sum(sub$is_RAEB1 == 1),
    stringsAsFactors = FALSE
  )
})
q_df <- do.call(rbind, q_rows)

# Explicit multiplicative interaction check (continuous & binary, no synergy claim!)
fit_int_cont <- glm(y_prog ~ is_RAEB1 + SIG_IMP_Immature_Stem * SIG_Tcell_Effector_TIS, data = tr_pure, family = binomial())
p_int_cont <- summary(fit_int_cont)$coefficients["SIG_IMP_Immature_Stem:SIG_Tcell_Effector_TIS", "Pr(>|z|)"]
fit_int_bin <- glm(y_prog ~ is_RAEB1 + imp_hi * tis_lo, data = tr_pure, family = binomial())
p_int_bin <- summary(fit_int_bin)$coefficients["imp_hi:tis_lo", "Pr(>|z|)"]
ft_q4_q1 <- fisher.test(matrix(c(q_df$mdsp_events[4], q_df$n[4] - q_df$mdsp_events[4],
                                 q_df$mdsp_events[1], q_df$n[1] - q_df$mdsp_events[1]), nrow = 2))
q_df$fisher_Q4_vs_Q1_OR <- round(as.numeric(ft_q4_q1$estimate), 3)
q_df$fisher_Q4_vs_Q1_p <- signif(ft_q4_q1$p.value, 4)
q_df$interaction_cont_p <- signif(p_int_cont, 4)
q_df$interaction_bin_p <- signif(p_int_bin, 4)
write.csv(q_df, file.path(out_dir, "08b_triage_4quadrant_pure_mds.csv"), row.names = FALSE)
print(q_df)

# 3. Clean 13_triage_firth_vs_glm.csv (remove invalid Firth_penLRT_p column)
cat("\n=== 3. Cleaning 13_triage_firth_vs_glm.csv ===\n")
f13_path <- file.path(out_dir, "13_triage_firth_vs_glm.csv")
df13 <- read.csv(f13_path, stringsAsFactors = FALSE)
if ("Firth_penLRT_p" %in% colnames(df13)) {
  df13$Firth_penLRT_p <- NULL
  write.csv(df13, f13_path, row.names = FALSE)
  cat("  Removed invalid Firth_penLRT_p column from 13_triage_firth_vs_glm.csv\n")
} else {
  cat("  Firth_penLRT_p already absent\n")
}

# 4. Exact Platform Signature Gene Coverage Audit (M12)
cat("\n=== 4. Exact Platform Signature Gene Coverage Audit ===\n")
locate_opt_repo <- function() {
  env_p <- Sys.getenv("OMICS_DATA_REPOS", unset = "")
  if (nzchar(env_p) && dir.exists(env_p)) return(env_p)
  host <- toupper(Sys.info()[["nodename"]])
  cand <- if (identical(host, "EVA00-ROG")) "D:/omics_data_repos" else "C:/omics_data_repos"
  if (dir.exists(cand)) return(cand)
  for (alt in c("C:/omics_data_repos", "D:/omics_data_repos")) if (dir.exists(alt)) return(alt)
  NULL
}
omics_root <- locate_opt_repo()
resolve_opt <- function(std_p, mir_rel) {
  cands <- c(std_p, if (!is.null(omics_root)) file.path(omics_root, mir_rel) else character(0))
  for (p in cands) if (file.exists(p)) return(p)
  stop(sprintf("Missing upstream matrix; checked: %s", paste(cands, collapse = " | ")))
}
expr194_path <- resolve_opt("data/raw/github/Karimi-Lab__MDS_MOFA/Data/GSE19429_exprs.rds", "MDS_MOFA_KarimiLab/测序数据/GSE19429_exprs.rds")
cnt220_path  <- resolve_opt("data/raw/geo_matrices/GSE220518/count_MDS.txt", "GSE220518/测序数据/count_MDS.txt")
stopifnot(file.exists(expr194_path), file.exists(cnt220_path))

expr194 <- as.matrix(readRDS(expr194_path))
cnt220 <- fread(cnt220_path, select = "gene_name")
genes_194 <- rownames(expr194)
genes_220 <- unique(cnt220$gene_name[!is.na(cnt220$gene_name) & nzchar(cnt220$gene_name)])

lsc17_names <- c("DNMT3B","ZBTB46","NYNRIN","ARHGAP22","LAPTM4B","MMRN1","DPYSL3","KIAA0125",
                 "CDK6","CPXM1","SOCS2","SMIM24","EMP1","NGFRAP1","CD34","AKR1C3","GPR56")
alias_map <- list(KIAA0125=c("KIAA0125","FAM30A"), NGFRAP1=c("NGFRAP1","BEX3"),
                  GPR56=c("GPR56","ADGRG1"), SMIM24=c("SMIM24","C19orf77"))
count_lsc <- function(pool) {
  sum(sapply(lsc17_names, function(g) {
    cands <- if (g %in% names(alias_map)) alias_map[[g]] else g
    any(cands %in% pool)
  }))
}

gene_sets <- list(
  SIG_EMK_Erythroid_Mega = c("GATA1","KLF1","EPOR","HBB","HBA1","HBA2","GYPA","GYPB","ALAS2","TFR2","ANK1","SPTA1","PF4","PPBP","ITGA2B","GP1BA","VWF","MPL","TAL1","NFE2"),
  SIG_IMP_Immature_Stem = c("CD34","HLF","MECOM","HOXA9","HOXA10","MEIS1","PROM1","HOPX","SOCS2","MLLT3","ERG","GATA2","FLT3","KIT","SPINK2","CRHBP","NPR3","AVP","MPO","ELANE","AZU1","PRTN3"),
  SIG_IFN_AntigenPres = c("IFIT1","IFIT2","IFIT3","IFI44","IFI44L","ISG15","MX1","MX2","OAS1","OAS2","STAT1","IRF7","IRF9","B2M","HLA-A","HLA-B","HLA-C","HLA-DRA","HLA-DRB1","TAP1","PSMB8","PSMB9"),
  SIG_Tcell_Effector_TIS = c("CD3D","CD3E","CD8A","CD8B","GZMA","GZMB","PRF1","IFNG","CXCL9","CXCL10","CCL5","NKG7","GNLY","STAT1","TBX21","EOMES"),
  SIG_Immune_Checkpoint_Exhaust = c("PDCD1","CD274","PDCD1LG2","HAVCR2","LAG3","TIGIT","CTLA4","TOX","ENTPD1","LAYN","GZMK","CD8A","CD8B","CD3D","CD3E","PRF1","GZMB"),
  SIG_Proliferation_CellCycle = c("MKI67","TOP2A","CDK1","CCNB1","CCNB2","CCNA2","BIRC5","AURKA","AURKB","PCNA","MCM2","MCM6","BUB1","NDC80","TYMS","RRM2")
)

cov_rows <- list(data.frame(
  signature = "SIG_LSC17_fixed",
  total_genes = 17L,
  gerstung_gse19429_found = count_lsc(genes_194),
  triage_gse220518_found = count_lsc(genes_220),
  shiozawa_note = "Precomputed 65 MOFA biological signatures (gene-level raw matrix under EGA)",
  stringsAsFactors = FALSE
))
for (sn in names(gene_sets)) {
  gs <- gene_sets[[sn]]
  cov_rows[[length(cov_rows) + 1]] <- data.frame(
    signature = sn,
    total_genes = length(gs),
    gerstung_gse19429_found = length(intersect(gs, genes_194)),
    triage_gse220518_found = length(intersect(gs, genes_220)),
    shiozawa_note = "Domain score aggregated from Karimi-Lab MDS_MOFA BMMNC94 signature matrix",
    stringsAsFactors = FALSE
  )
}
cov_df <- do.call(rbind, cov_rows)
write.csv(cov_df, file.path(out_dir, "23_signature_gene_coverage.csv"), row.names = FALSE)
print(cov_df)
cat("=== DONE 26b ===\n")
