# 17_generate_publication_figures.R
# Generates 5 publication-grade 300 DPI multi-panel figures (PNG + PDF) for the
# Route 1 manuscript (Briefings in Bioinformatics / HemaSphere / Blood Advances).

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(survival)
  library(scales)
})

fig_dir <- "results/route1_synthesis/figures"
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# Common clean journal theme
theme_pub <- function(base_size = 9.5) {
  theme_bw(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", size = base_size + 1.5, hjust = 0),
      plot.subtitle = element_text(size = base_size - 0.8, color = "grey30", hjust = 0),
      strip.background = element_rect(fill = "#EDF2F7", color = "grey65"),
      strip.text = element_text(face = "bold", size = base_size - 0.5),
      panel.grid.minor = element_blank(),
      legend.background = element_blank(),
      legend.key = element_blank()
    )
}

# ==============================================================================
# FIGURE 1: 41-Variable IPSS-M Completeness Heatmap + Missing-Gene Sensitivity
# ==============================================================================
audit <- read.csv("results/ipssm_field_audit_matrix.csv", stringsAsFactors = FALSE)
cohort_cols <- setdiff(colnames(audit), c("Domain", "IPSSM_Variable"))
nice_cohorts <- c(
  IPSSMstudy_Benchmark_2957 = "IPSSMstudy\n(N=2,957)",
  Shiozawa_2017_BMMNC94_OpenGitHub = "Shiozawa BMMNC\n(Open, n=94)",
  Shiozawa_2017_Full214_EGA = "Shiozawa Full\n(EGA, n=214)",
  Gerstung_2015_GSE58831 = "Gerstung CD34+\n(GSE58831, n=124)",
  Pellagatti_2018_GSE114922_GEO = "Pellagatti CD34+\n(GEO, n=82)",
  TRIAGE_MDS_2025_GSE220518_256394_GEO = "TRIAGE-MDS\n(GEO, n=185/175)",
  Pellagatti_2010_GSE19429 = "Pellagatti CD34+\n(GSE19429, n=183)",
  Cabezon_2021_GSE152710 = "Cabezon 450K\n(GSE152710, n=73)"
)

hm_rows <- list()
for (cc in names(nice_cohorts)) {
  vals <- audit[[cc]]
  st <- ifelse(grepl("^YES", vals), "Available",
        ifelse(grepl("^PARTIAL|^DERIV", vals), "Partial / Derivable", "Missing"))
  hm_rows[[length(hm_rows) + 1]] <- data.frame(
    Domain = factor(audit$Domain, levels = unique(audit$Domain)),
    Variable = factor(audit$IPSSM_Variable, levels = rev(unique(audit$IPSSM_Variable))),
    Cohort = factor(nice_cohorts[cc], levels = unname(nice_cohorts)),
    Status = factor(st, levels = c("Available", "Partial / Derivable", "Missing")),
    stringsAsFactors = FALSE
  )
}
hm_df <- do.call(rbind, hm_rows)

p1a <- ggplot(hm_df, aes(x = Cohort, y = Variable, fill = Status)) +
  geom_tile(color = "white", linewidth = 0.35) +
  scale_fill_manual(values = c("Available" = "#1B7837", "Partial / Derivable" = "#F1C40F", "Missing" = "#D73027")) +
  facet_grid(Domain ~ ., scales = "free_y", space = "free_y") +
  labs(
    title = "A. 41-Variable Official IPSS-M Field Audit Across Public MDS Cohorts",
    subtitle = "Evaluated against official papaemmelab/ipssm R package schema",
    x = NULL, y = NULL, fill = "Field Status"
  ) +
  theme_pub(8.5) +
  theme(
    axis.text.x = element_text(angle = 28, hjust = 1, size = 7.8, face = "bold"),
    axis.text.y = element_text(size = 6.8),
    strip.text.y = element_text(angle = 0, size = 7.5),
    legend.position = "bottom"
  )

# Panel B: Missing-Gene Sensitivity (Best / Mean / Worst)
sens <- read.csv("results/prototype_validation/06_missing_gene_sensitivity.csv", stringsAsFactors = FALSE)
sens$Label <- ifelse(grepl("Shiozawa", sens$cohort),
                     "Shiozawa BMMNC (36/41 fields; median width 0.67)\nAddon: Mature_Myeloid (LFS, n=78)",
                     "Gerstung CD34+ (29/41 fields; median width 1.82)\nAddon: IFN_AntigenPres (OS, n=82)")
sens$Scenario <- factor(toupper(sens$ipssm_scen), levels = c("BEST", "MEAN", "WORST"))
sens$txt <- sprintf("dC=%+.3f\np=%.3f", sens$dC_oof, sens$LRT_p)

p1b <- ggplot(sens, aes(x = Scenario, y = dC_oof, fill = Scenario)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey40") +
  geom_col(width = 0.52, alpha = 0.9) +
  geom_errorbar(aes(ymin = dC_oof_ci_lo, ymax = dC_oof_ci_hi), width = 0.16, linewidth = 0.6) +
  geom_text(aes(y = ifelse(dC_oof >= 0, dC_oof_ci_hi + 0.008, dC_oof_ci_lo - 0.008),
                vjust = ifelse(dC_oof >= 0, 0, 1), label = txt),
            size = 2.5, lineheight = 0.95) +
  scale_fill_manual(values = c("BEST" = "#2E86C1", "MEAN" = "#1B4F72", "WORST" = "#A93226")) +
  facet_wrap(~ Label, ncol = 1) +
  coord_cartesian(ylim = c(-0.145, 0.155)) +
  labs(
    title = "B. Missing-Gene Imputation Sensitivity",
    subtitle = "Incomplete IPSS-M inputs destabilize incremental signal",
    x = "IPSS-M Missing-Gene Scenario", y = "Out-of-Fold Delta C-index (95% Boot CI)"
  ) +
  theme_pub(8.5) +
  theme(legend.position = "none")

# Panel C: Cross-Cohort Anonymous Overlap Audit
ov_df <- data.frame(
  Pair = factor(c("GSE58831 vs\nGSE19429\n(Explicit ID)", "GSE58831 vs\nPapaemmanuil 2013\n(Explicit ID)",
                  "Shiozawa Full vs\nIPSSMstudy\n(Fingerprint)", "Shiozawa BMMNC94 vs\nIPSSMstudy\n(Fingerprint)",
                  "Gerstung 124 vs\nIPSSMstudy\n(Fingerprint)"),
                levels = rev(c("GSE58831 vs\nGSE19429\n(Explicit ID)", "GSE58831 vs\nPapaemmanuil 2013\n(Explicit ID)",
                               "Shiozawa Full vs\nIPSSMstudy\n(Fingerprint)", "Shiozawa BMMNC94 vs\nIPSSMstudy\n(Fingerprint)",
                               "Gerstung 124 vs\nIPSSMstudy\n(Fingerprint)"))),
  Pct = c(73.0, 78.0, 12.6, 7.7, 8.5),
  Lbl = c("116/159 (73.0%)", "124/159 (78.0%)", ">=26/206 (12.6%)", ">=7/91 (7.7%)", ">=9/106 (8.5%)"),
  Type = c("Explicit GEO/ID Overlap", "Explicit GEO/ID Overlap", rep("Anonymous IPSSMstudy Fingerprint", 3))
)

p1c <- ggplot(ov_df, aes(x = Pct, y = Pair, fill = Type)) +
  geom_col(width = 0.6) +
  geom_text(aes(label = Lbl), hjust = -0.08, size = 2.7, fontface = "bold") +
  scale_fill_manual(values = c("Explicit GEO/ID Overlap" = "#E67E22", "Anonymous IPSSMstudy Fingerprint" = "#C0392B")) +
  coord_cartesian(xlim = c(0, 108)) +
  labs(
    title = "C. Hidden Cross-Cohort Patient Overlap",
    subtitle = "Detected via explicit IDs & anonymized clinical-mutation fingerprints",
    x = "Minimum Verified Overlap (%)", y = NULL, fill = NULL
  ) +
  theme_pub(8.5) +
  theme(legend.position = "bottom")

fig1 <- p1a | (p1b / p1c + plot_layout(heights = c(1.25, 1)))
fig1 <- fig1 + plot_layout(widths = c(1.35, 1))
ggsave(file.path(fig_dir, "Fig1_IPSSM_Audit_and_Trap1_Leakage.png"), fig1, width = 13.5, height = 9.2, dpi = 300)
ggsave(file.path(fig_dir, "Fig1_IPSSM_Audit_and_Trap1_Leakage.pdf"), fig1, width = 13.5, height = 9.2)

# ==============================================================================
# FIGURE 2: Computational Proof of GEO Compartment Misannotation & Genotype Coupling
# ==============================================================================
sc <- read.csv("results/route1_synthesis/06b_compartment_sample_scores.csv", stringsAsFactors = FALSE)
cm <- read.csv("results/route1_synthesis/06_compartment_misannotation_proof.csv", stringsAsFactors = FALSE)

p2a <- ggplot(sc, aes(x = HSPC_rank_pct, y = MatureImmune_rank_pct, color = cohort)) +
  geom_point(alpha = 0.72, size = 1.9) +
  stat_ellipse(level = 0.90, linewidth = 0.7, linetype = "dashed") +
  scale_color_manual(values = c(
    "GSE114922 (True CD34+ RNA-seq, n=90)" = "#1F618D",
    "GSE220518 (GEO-mislabeled CD34+, True BMMNC, n=192)" = "#C0392B"
  )) +
  labs(
    title = "A. Sample-Level Compartment Separation (57,773 Common Genes)",
    subtitle = "Scale-invariant within-sample rank percentiles expose GEO misannotation",
    x = "Mean HSPC Marker Rank Percentile (7 genes, %)",
    y = "Mean Mature T/NK & Myeloid Marker Rank (%)",
    color = NULL
  ) +
  theme_pub(9) +
  theme(legend.position = "bottom", legend.direction = "vertical")

cm$gene <- factor(cm$gene, levels = rev(cm$gene))
p2b <- ggplot(cm, aes(x = delta_pct_BMMNC_minus_CD34, y = gene, fill = compartment)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  geom_col(width = 0.68) +
  geom_text(aes(x = ifelse(delta_pct_BMMNC_minus_CD34 >= 0, delta_pct_BMMNC_minus_CD34 + 0.8, delta_pct_BMMNC_minus_CD34 - 0.8),
                hjust = ifelse(delta_pct_BMMNC_minus_CD34 >= 0, 0, 1),
                label = sprintf("%+.1f%%", delta_pct_BMMNC_minus_CD34)),
            size = 2.6, fontface = "bold") +
  scale_fill_manual(values = c(
    "HSPC / CD34+ Stem-Progenitor" = "#2980B9",
    "Mature T / NK Cell" = "#C0392B",
    "Mature Myeloid / Granulocyte" = "#D35400"
  )) +
  coord_cartesian(xlim = c(-20, 44)) +
  labs(
    title = "B. Canonical Marker Rank Shift (GSE220518 minus GSE114922)",
    subtitle = "CD34/PROM1/KIT collapse (p < 1e-30); CD8A/CD3D/CD3E/FCGR3B surge (p < 1e-50)",
    x = "Median Within-Sample Rank Percentile Shift (%)", y = NULL, fill = "Lineage"
  ) +
  theme_pub(9) +
  theme(legend.position = "bottom")

# Panel C: Biological Genotype Coupling (SF3B1 vs WT on EMK / IMP-EMK across GSE114922 & GSE220518)
g114 <- read.csv("data/processed/modeling/gse114922_cd34_90_transcriptome_ready.csv", stringsAsFactors = FALSE)
g114_m <- g114[grepl("Myelodysplastic", g114$char_disease_status, ignore.case = TRUE), ]
triage <- read.csv("results/triage_gse220518_validation/gse220518_169_multimodal.csv", stringsAsFactors = FALSE)

box_df <- rbind(
  data.frame(Panel = "GSE114922 CD34+ (n=82)\nSF3B1 vs WT: EMK (p=1.15e-6)",
             Group = ifelse(g114_m$char_sf3b1_mutational_status == "MUT", "SF3B1-mut (n=28)", "WT (n=54)"),
             Value = as.numeric(scale(g114_m$SIG_EMK_Erythroid_Mega)), stringsAsFactors = FALSE),
  data.frame(Panel = "TRIAGE GSE220518 BMMNC (n=169)\nSF3B1 vs WT: IMP-EMK (p=6.67e-5)",
             Group = ifelse(triage$m_SF3B1 == 1, "SF3B1-mut (n=62)", "WT (n=107)"),
             Value = as.numeric(scale(triage$SIG_IMP_minus_EMK)), stringsAsFactors = FALSE),
  data.frame(Panel = "TRIAGE GSE220518 BMMNC (n=169)\nMDSp vs MDS: IMP Stem (p=0.0017)",
             Group = ifelse(triage$y_prog == 1, "MDSp Rapid Prog (n=30)", "Stable MDS (n=139)"),
             Value = as.numeric(scale(triage$SIG_IMP_Immature_Stem)), stringsAsFactors = FALSE),
  data.frame(Panel = "TRIAGE GSE220518 BMMNC (n=169)\nMDSp vs MDS: T-cell TIS (p=0.042)",
             Group = ifelse(triage$y_prog == 1, "MDSp Rapid Prog (n=30)", "Stable MDS (n=139)"),
             Value = as.numeric(scale(triage$SIG_Tcell_Effector_TIS)), stringsAsFactors = FALSE)
)

p2c <- ggplot(box_df, aes(x = Group, y = Value, fill = Group)) +
  geom_boxplot(width = 0.52, outlier.shape = NA, alpha = 0.78) +
  geom_jitter(width = 0.14, size = 0.9, alpha = 0.45) +
  facet_wrap(~ Panel, scales = "free_x", ncol = 4) +
  scale_fill_manual(values = c(
    "SF3B1-mut (n=28)" = "#27AE60", "WT (n=54)" = "#7F8C8D",
    "SF3B1-mut (n=62)" = "#27AE60", "WT (n=107)" = "#7F8C8D",
    "MDSp Rapid Prog (n=30)" = "#C0392B", "Stable MDS (n=139)" = "#2980B9"
  )) +
  labs(
    title = "C. Biological Sanity Coupling of Prespecified Axes Across Genotypes & Rapid Progression",
    x = NULL, y = "Standardized Signature Score (Z)"
  ) +
  theme_pub(8.5) +
  theme(legend.position = "none", axis.text.x = element_text(angle = 15, hjust = 1, size = 7.5))

fig2 <- (p2a | p2b) / p2c + plot_layout(heights = c(1.25, 0.95))
ggsave(file.path(fig_dir, "Fig2_Compartment_Audit_and_Genotype_Coupling.png"), fig2, width = 13.5, height = 8.8, dpi = 300)
ggsave(file.path(fig_dir, "Fig2_Compartment_Audit_and_Genotype_Coupling.pdf"), fig2, width = 13.5, height = 8.8)

# ==============================================================================
# FIGURE 3: Random-Effects Meta-Analysis Forest + 4th Cohort GSE19429 Replication
# ==============================================================================
st_eff <- read.csv("results/route1_synthesis/01_study_level_adjusted_effects.csv", stringsAsFactors = FALSE)
meta_hr <- read.csv("results/route1_synthesis/02_random_effects_meta_HR.csv", stringsAsFactors = FALSE)
rep19429 <- read.csv("results/route1_synthesis/08_gse19429_4th_cohort_nonoverlap_replication.csv", stringsAsFactors = FALSE)

# Build clean multi-cohort forest table for Panel A (Official IPSS-M Adjusted HRs + Pooled RE Meta)
mk_row <- function(grp, lbl, est, lo, hi, pval, is_pool = FALSE, note = "") {
  data.frame(Group = grp, Label = lbl, est = est, lo = lo, hi = hi, p = pval, is_pool = is_pool, note = note, stringsAsFactors = FALSE)
}

get_st <- function(pil, ep, coh) st_eff[st_eff$pillar == pil & st_eff$endpoint_type == ep & st_eff$cohort == coh, ][1, ]

s1l <- get_st("Pillar1_Maturity_Protective", "LFS (HR)", "Shiozawa_BMMNC_NonOv")
g1l <- get_st("Pillar1_Maturity_Protective", "LFS (HR)", "Gerstung_CD34_PureNonOv")
m1l <- meta_hr[1, ]

s1o <- get_st("Pillar1_Maturity_Protective", "OS (HR)", "Shiozawa_BMMNC_NonOv")
g1o <- get_st("Pillar1_Maturity_Protective", "OS (HR)", "Gerstung_CD34_NonOv")
m1o <- meta_hr[2, ]

s1bl <- get_st("Pillar1_Immature_Adverse", "LFS (HR)", "Shiozawa_BMMNC_NonOv")
g1bl <- get_st("Pillar1_Immature_Adverse", "LFS (HR)", "Gerstung_CD34_PureNonOv")
m1bl <- meta_hr[3, ]

sagl <- get_st("NegCtrl_Aging_Inflam", "OS (HR)", "Shiozawa_BMMNC_NonOv")
gagl <- get_st("NegCtrl_Aging_Inflam", "OS (HR)", "Gerstung_CD34_NonOv")
mago <- meta_hr[6, ]

forest_a <- rbind(
  mk_row("1. Differentiation Maturity (LFS)\nIPSS-M Adjusted HR", "Shiozawa BMMNC (n=78, 16 ev)", s1l$effect, s1l$ci_lo, s1l$ci_hi, s1l$p),
  mk_row("1. Differentiation Maturity (LFS)\nIPSS-M Adjusted HR", "Gerstung CD34+ (n=76, 29 ev)", g1l$effect, g1l$ci_lo, g1l$ci_hi, g1l$p),
  mk_row("1. Differentiation Maturity (LFS)\nIPSS-M Adjusted HR", "POOLED RE Meta (N=154, I2=0%)", m1l$pooled_HR, m1l$ci_lo, m1l$ci_hi, m1l$p_meta, TRUE),

  mk_row("2. Differentiation Maturity (OS)\nIPSS-M Adjusted HR", "Shiozawa BMMNC (n=83, 20 ev)", s1o$effect, s1o$ci_lo, s1o$ci_hi, s1o$p),
  mk_row("2. Differentiation Maturity (OS)\nIPSS-M Adjusted HR", "Gerstung CD34+ (n=82, 27 ev)", g1o$effect, g1o$ci_lo, g1o$ci_hi, g1o$p),
  mk_row("2. Differentiation Maturity (OS)\nIPSS-M Adjusted HR", "POOLED RE Meta (N=165, I2=0%)", m1o$pooled_HR, m1o$ci_lo, m1o$ci_hi, m1o$p_meta, TRUE),

  mk_row("3. Immature Shift IMP-EMK (LFS)\nIPSS-M Adjusted HR", "Shiozawa BMMNC (n=78, 16 ev)", s1bl$effect, s1bl$ci_lo, s1bl$ci_hi, s1bl$p),
  mk_row("3. Immature Shift IMP-EMK (LFS)\nIPSS-M Adjusted HR", "Gerstung CD34+ (n=76, 29 ev)", g1bl$effect, g1bl$ci_lo, g1bl$ci_hi, g1bl$p),
  mk_row("3. Immature Shift IMP-EMK (LFS)\nIPSS-M Adjusted HR", "POOLED RE Meta (N=154, I2=0%)", m1bl$pooled_HR, m1bl$ci_lo, m1bl$ci_hi, m1bl$p_meta, TRUE),

  mk_row("4. Negative Control: Aging PC1 (OS)\nIPSS-M Adjusted HR", "Shiozawa BMMNC (n=83, 20 ev)", sagl$effect, sagl$ci_lo, sagl$ci_hi, sagl$p),
  mk_row("4. Negative Control: Aging PC1 (OS)\nIPSS-M Adjusted HR", "Gerstung CD34+ (n=82, 27 ev)", gagl$effect, gagl$ci_lo, gagl$ci_hi, gagl$p),
  mk_row("4. Negative Control: Aging PC1 (OS)\nIPSS-M Adjusted HR", "POOLED RE Meta (N=165, I2=0%)", mago$pooled_HR, mago$ci_lo, mago$ci_hi, mago$p_meta, TRUE)
)
forest_a$Label <- factor(forest_a$Label, levels = rev(unique(forest_a$Label)))
forest_a$txt <- sprintf("%.2f (%.2f-%.2f) p=%.4f", forest_a$est, forest_a$lo, forest_a$hi, forest_a$p)

p3a <- ggplot(forest_a, aes(x = est, y = Label, color = is_pool, shape = is_pool)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey40") +
  geom_errorbarh(aes(xmin = pmax(lo, 0.30), xmax = pmin(hi, 3.2)), height = 0.22, linewidth = 0.75) +
  geom_point(aes(size = is_pool)) +
  geom_text(aes(x = pmin(hi, 3.2) * 1.05, label = txt), hjust = 0, size = 2.6, fontface = "bold", show.legend = FALSE) +
  scale_x_log10(limits = c(0.30, 8.8), breaks = c(0.4, 0.6, 1.0, 1.5, 2.5)) +
  scale_color_manual(values = c("FALSE" = "#34495E", "TRUE" = "#C0392B")) +
  scale_shape_manual(values = c("FALSE" = 16, "TRUE" = 18)) +
  scale_size_manual(values = c("FALSE" = 2.6, "TRUE" = 4.2)) +
  facet_wrap(~ Group, scales = "free_y", ncol = 1) +
  labs(
    title = "A. Random-Effects Meta-Analysis (Official IPSS-M Adjusted, Non-Overlapping)",
    subtitle = "DerSimonian-Laird pooling across Shiozawa BMMNC + Gerstung CD34+ (I2 = 0% across all axes)",
    x = "IPSS-M-Adjusted Hazard Ratio per +1 SD (log scale, 95% CI)", y = NULL
  ) +
  theme_pub(8.8) +
  theme(legend.position = "none")

# Panel B: 4th Cohort GSE19429 Strictly Non-Overlapping (n=61, 24 deaths) + 3-Cohort Stouffer Z Barplot
r61 <- rep19429[startsWith(rep19429$subset, "Strictly_NonOverlap"), ]
r61$Feature_Lbl <- c("EMK Erythroid/Mega\n(Pillar 1: Protective)", "IMP Immature Stem", "IMP minus EMK\n(Pillar 1B: Adverse)",
                     "IFN / Antigen Pres", "AML LSC17 Fixed\n(Negative Control)")
r61$Feature_Lbl <- factor(r61$Feature_Lbl, levels = rev(r61$Feature_Lbl))
r61$sig <- ifelse(r61$uni_p < 0.05, "p < 0.05", "Null (p >= 0.05)")
r61$txt <- sprintf("HR=%.2f (p=%.4f)\nadj-RAEB p=%.4f", r61$uni_HR, r61$uni_p, r61$adj_RAEB_p)

p3b <- ggplot(r61, aes(x = uni_HR, y = Feature_Lbl, color = sig)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey40") +
  geom_errorbarh(aes(xmin = uni_lo, xmax = uni_hi), height = 0.22, linewidth = 0.75) +
  geom_point(size = 3.0) +
  geom_text(aes(x = uni_hi * 1.06, label = txt), hjust = 0, size = 2.5, lineheight = 0.95, show.legend = FALSE) +
  scale_x_log10(limits = c(0.22, 6.5), breaks = c(0.3, 0.5, 1.0, 2.0)) +
  scale_color_manual(values = c("p < 0.05" = "#1B7837", "Null (p >= 0.05)" = "#7F8C8D")) +
  labs(
    title = "B. 4th Non-Overlapping Cohort Replication",
    subtitle = "GSE19429 excluded from GSE58831 (n=61 OS, 24 deaths); EMK C=0.726 vs LSC17 C=0.511",
    x = "OS Hazard Ratio per +1 SD (log scale, 95% CI)", y = NULL, color = NULL
  ) +
  theme_pub(8.8) +
  theme(legend.position = "bottom")

# Panel C: 3-Cohort Cross-Endpoint Directional Stouffer Z-scores (N=245-323)
stouff <- read.csv("results/route1_synthesis/03_multicohort_stouffer_synthesis.csv", stringsAsFactors = FALSE)
stouff$Short <- c(
  "Pillar 1B: Immature IMP/Stem\n(3 Cohorts, N=323, 75 ev; adj 10Mut)",
  "Pillar 1B: Immature IMP/Stem\n(3 Cohorts, N=323, 75 ev; adj RAEB1)",
  "Pillar 2: BMMNC T-cell TIS\n(2 BMMNC Cohorts, N=247, 46 ev; 10Mut)",
  "Pillar 2: BMMNC T-cell TIS\n(2 BMMNC Cohorts, N=252, 50 ev; RAEB1)",
  "Neg Control: AML LSC17 Fixed\n(2 Cohorts, N=245, 59 ev; adj 10Mut)"
)
stouff$Short <- factor(stouff$Short, levels = rev(stouff$Short))
stouff$Dir <- ifelse(stouff$p_stouffer < 0.05 & stouff$Z_stouffer > 0, "Adverse (p < 0.05)",
              ifelse(stouff$p_stouffer < 0.05 & stouff$Z_stouffer < 0, "Protective (p < 0.05)", "Not Significant"))

p3c <- ggplot(stouff, aes(x = Z_stouffer, y = Short, fill = Dir)) +
  geom_vline(xintercept = c(-1.96, 0, 1.96), linetype = c("dotted", "dashed", "dotted"), color = "grey45") +
  geom_col(width = 0.62) +
  geom_text(aes(x = ifelse(Z_stouffer >= 0, Z_stouffer + 0.12, Z_stouffer - 0.12),
                hjust = ifelse(Z_stouffer >= 0, 0, 1),
                label = sprintf("Z=%+.2f\np=%.4f", Z_stouffer, p_stouffer)),
            size = 2.5, lineheight = 0.9, fontface = "bold") +
  scale_fill_manual(values = c("Adverse (p < 0.05)" = "#C0392B", "Protective (p < 0.05)" = "#1F618D", "Not Significant" = "#95A5A6")) +
  coord_cartesian(xlim = c(-3.4, 4.4)) +
  labs(
    title = "C. Multi-Cohort Event-Weighted Stouffer Synthesis",
    subtitle = "Combining Shiozawa + Gerstung (IPSS-M) + TRIAGE-MDS GSE220518",
    x = "Combined Directional Stouffer Z-score (dotted lines: p=0.05)", y = NULL, fill = NULL
  ) +
  theme_pub(8.8) +
  theme(legend.position = "bottom")

fig3 <- p3a | (p3b / p3c + plot_layout(heights = c(1.05, 1)))
fig3 <- fig3 + plot_layout(widths = c(1.22, 1))
ggsave(file.path(fig_dir, "Fig3_CrossCohort_MetaAnalysis_and_4thCohort.png"), fig3, width = 14.0, height = 8.8, dpi = 300)
ggsave(file.path(fig_dir, "Fig3_CrossCohort_MetaAnalysis_and_4thCohort.pdf"), fig3, width = 14.0, height = 8.8)

# ==============================================================================
# FIGURE 4: Trap 3 (Single Axis vs Multi-Feature Ridge OOF) + OOF Decision Curve Analysis
# ==============================================================================
s_lfs <- read.csv("results/prototype_validation/02_shiozawa_nonov87_LFS_single_domains.csv", stringsAsFactors = FALSE)
s_os  <- read.csv("results/prototype_validation/02c_shiozawa_nonov87_OS_single_domains.csv", stringsAsFactors = FALSE)
g_lfs <- read.csv("results/prototype_validation/03c_gerstung_pure_nonov81_LFS_single_signatures.csv", stringsAsFactors = FALSE)
ridge <- read.csv("results/prototype_validation/04_nested_cv_multifeature_ridge.csv", stringsAsFactors = FALSE)
tr_val <- read.csv("results/triage_gse220518_validation/gse220518_169_fair_baseline_validation.csv", stringsAsFactors = FALSE)
tr_fair <- tr_val[tr_val$baseline == "RAEB1+10Mut_Ridge", ]

cmp_df <- data.frame(
  Cohort = c(
    rep("Shiozawa BMMNC\n(LFS, n=78)", 3),
    rep("Shiozawa BMMNC\n(OS, n=83)", 3),
    rep("Gerstung CD34+\n(LFS, n=76)", 3),
    rep("TRIAGE GSE220518\n(MDSp, n=169)", 3)
  ),
  Model = c(
    "+ TE_LTR (1-axis)", "+ Mature_Myeloid (1-axis)", "+ 16-Domain Ridge (Nested CV)",
    "+ TE_LTR (1-axis)", "+ TE_LINE (1-axis)", "+ 16-Domain Ridge (Nested CV)",
    "+ EMK (1-axis)", "+ LSC17 Fixed (Neg Ctrl)", "+ 13-Sig Ridge (Nested CV)",
    "+ IMP_Stem (1-axis)", "+ Tcell_TIS (1-axis)", "+ LSC17 Fixed (Neg Ctrl)"
  ),
  Delta = c(
    s_lfs$dC_oof[s_lfs$feature == "TE_LTR_log2"], s_lfs$dC_oof[s_lfs$feature == "DOM_Mature_Myeloid"], ridge$dC_oof[1],
    s_os$dC_oof[s_os$feature == "TE_LTR_log2"], s_os$dC_oof[s_os$feature == "TE_LINE_log2"], ridge$dC_oof[4],
    g_lfs$dC_oof[g_lfs$feature == "SIG_EMK_Erythroid_Mega"], g_lfs$dC_oof[g_lfs$feature == "SIG_LSC17_fixed"], ridge$dC_oof[7],
    tr_fair$dAUC_oof[tr_fair$addon == "+ IMP_Immature_Stem"], tr_fair$dAUC_oof[tr_fair$addon == "+ Tcell_Effector_TIS"], tr_fair$dAUC_oof[tr_fair$addon == "+ LSC17_fixed"]
  ),
  Lo = c(
    s_lfs$dC_oof_ci_lo[s_lfs$feature == "TE_LTR_log2"], s_lfs$dC_oof_ci_lo[s_lfs$feature == "DOM_Mature_Myeloid"], ridge$dC_ci_lo[1],
    s_os$dC_oof_ci_lo[s_os$feature == "TE_LTR_log2"], s_os$dC_oof_ci_lo[s_os$feature == "TE_LINE_log2"], ridge$dC_ci_lo[4],
    g_lfs$dC_oof_ci_lo[g_lfs$feature == "SIG_EMK_Erythroid_Mega"], g_lfs$dC_oof_ci_lo[g_lfs$feature == "SIG_LSC17_fixed"], ridge$dC_ci_lo[7],
    tr_fair$dAUC_ci_lo[tr_fair$addon == "+ IMP_Immature_Stem"], tr_fair$dAUC_ci_lo[tr_fair$addon == "+ Tcell_Effector_TIS"], tr_fair$dAUC_ci_lo[tr_fair$addon == "+ LSC17_fixed"]
  ),
  Hi = c(
    s_lfs$dC_oof_ci_hi[s_lfs$feature == "TE_LTR_log2"], s_lfs$dC_oof_ci_hi[s_lfs$feature == "DOM_Mature_Myeloid"], ridge$dC_ci_hi[1],
    s_os$dC_oof_ci_hi[s_os$feature == "TE_LTR_log2"], s_os$dC_oof_ci_hi[s_os$feature == "TE_LINE_log2"], ridge$dC_ci_hi[4],
    g_lfs$dC_oof_ci_hi[g_lfs$feature == "SIG_EMK_Erythroid_Mega"], g_lfs$dC_oof_ci_hi[g_lfs$feature == "SIG_LSC17_fixed"], ridge$dC_ci_hi[7],
    tr_fair$dAUC_ci_hi[tr_fair$addon == "+ IMP_Immature_Stem"], tr_fair$dAUC_ci_hi[tr_fair$addon == "+ Tcell_Effector_TIS"], tr_fair$dAUC_ci_hi[tr_fair$addon == "+ LSC17_fixed"]
  ),
  Category = c(
    "Prespecified Single Axis", "Prespecified Single Axis", "Multi-Feature Ridge / Neg Ctrl",
    "Prespecified Single Axis", "Prespecified Single Axis", "Multi-Feature Ridge / Neg Ctrl",
    "Prespecified Single Axis", "Multi-Feature Ridge / Neg Ctrl", "Multi-Feature Ridge / Neg Ctrl",
    "Prespecified Single Axis", "Prespecified Single Axis", "Multi-Feature Ridge / Neg Ctrl"
  ),
  stringsAsFactors = FALSE
)

p4a <- ggplot(cmp_df, aes(x = Delta, y = reorder(Model, Delta), color = Category)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  geom_errorbarh(aes(xmin = Lo, xmax = Hi), height = 0.22, linewidth = 0.7) +
  geom_point(size = 2.8) +
  geom_text(aes(x = Hi + 0.006, label = sprintf("%+.3f", Delta)), hjust = 0, size = 2.6, fontface = "bold", show.legend = FALSE) +
  scale_color_manual(values = c("Prespecified Single Axis" = "#1F618D", "Multi-Feature Ridge / Neg Ctrl" = "#884EA0")) +
  coord_cartesian(xlim = c(-0.11, 0.165)) +
  facet_wrap(~ Cohort, scales = "free_y", ncol = 2) +
  labs(
    title = "A. Strictly Out-of-Fold Delta C-index / Delta AUC: Prespecified Single Axis vs Multi-Feature Ridge",
    subtitle = "Low-dimensional prior axes consistently yield positive point gains; multi-feature Ridge & LSC17 degrade performance",
    x = "Out-of-Fold Incremental Discrimination (95% Paired Bootstrap CI)", y = NULL, color = NULL
  ) +
  theme_pub(8.8) +
  theme(legend.position = "bottom")

# Panel B: OOF Decision Curve Analysis across 4 panels
dca <- read.csv("results/route1_synthesis/04_oof_decision_curve_analysis.csv", stringsAsFactors = FALSE)
dca_long <- rbind(
  data.frame(cohort_model = dca$cohort_model, threshold = dca$threshold, Strategy = "Treat All", NB = dca$NB_all),
  data.frame(cohort_model = dca$cohort_model, threshold = dca$threshold, Strategy = "Treat None", NB = dca$NB_none),
  data.frame(cohort_model = dca$cohort_model, threshold = dca$threshold, Strategy = "Baseline (IPSS-M / Fair Genetic)", NB = dca$NB_base),
  data.frame(cohort_model = dca$cohort_model, threshold = dca$threshold, Strategy = "Baseline + Prespecified Axis (OOF)", NB = dca$NB_new)
)
dca_long$Strategy <- factor(dca_long$Strategy, levels = c("Baseline + Prespecified Axis (OOF)", "Baseline (IPSS-M / Fair Genetic)", "Treat All", "Treat None"))

p4b <- ggplot(dca_long, aes(x = threshold * 100, y = NB, color = Strategy, linetype = Strategy)) +
  geom_line(linewidth = 0.9) +
  scale_color_manual(values = c(
    "Baseline + Prespecified Axis (OOF)" = "#C0392B",
    "Baseline (IPSS-M / Fair Genetic)" = "#1F618D",
    "Treat All" = "grey55", "Treat None" = "black"
  )) +
  scale_linetype_manual(values = c(
    "Baseline + Prespecified Axis (OOF)" = "solid",
    "Baseline (IPSS-M / Fair Genetic)" = "solid",
    "Treat All" = "dashed", "Treat None" = "dotted"
  )) +
  coord_cartesian(ylim = c(-0.03, 0.35), xlim = c(5, 45)) +
  facet_wrap(~ cohort_model, scales = "free_y", ncol = 2) +
  labs(
    title = "B. Out-of-Fold Decision Curve Analysis (Vickers & Elkin Net Benefit)",
    subtitle = "Evaluated across clinically actionable 5%-45% risk thresholds (3-year landmark for survival cohorts)",
    x = "Decision Risk Threshold Probability (%)", y = "Net Benefit", color = NULL, linetype = NULL
  ) +
  theme_pub(8.8) +
  theme(legend.position = "bottom")

fig4 <- p4a / p4b + plot_layout(heights = c(0.95, 1.15))
ggsave(file.path(fig_dir, "Fig4_OOF_Benchmark_Ridge_vs_SingleAxis_and_DCA.png"), fig4, width = 12.8, height = 10.0, dpi = 300)
ggsave(file.path(fig_dir, "Fig4_OOF_Benchmark_Ridge_vs_SingleAxis_and_DCA.pdf"), fig4, width = 12.8, height = 10.0)

# ==============================================================================
# FIGURE 5: Clinical Spotlight — Re-stratifying Occult High-Risk Lower-Risk MDS
# ==============================================================================
shio <- read.csv("data/processed/modeling/shiozawa_bmmnc94_multimodal.csv", stringsAsFactors = FALSE)
gerst <- read.csv("data/processed/modeling/gerstung_gse19429_91_multimodal.csv", stringsAsFactors = FALSE)
lr_cats <- c("Very Low", "Low", "Moderate Low")

make_km <- function(sf, lbls) {
  out <- list(); idx <- 1
  for (i in seq_along(sf$strata)) {
    n_i <- sf$strata[i]; sel <- idx:(idx + n_i - 1); idx <- idx + n_i
    out[[i]] <- data.frame(time = c(0, sf$time[sel]), surv = c(1, sf$surv[sel]),
                           lo = c(1, sf$lower[sel]), hi = c(1, sf$upper[sel]),
                           group = lbls[i], stringsAsFactors = FALSE)
  }
  do.call(rbind, out)
}

# Panel A: Shiozawa LR-IPSS-M (n=56) TE_LTR top tertile
s_lr <- shio[shio$is_ipssm_overlap == 0 & shio$IPSSMcat_mean %in% lr_cats & is.finite(shio$LFS_YEARS) & shio$LFS_YEARS > 0, ]
q_te <- quantile(s_lr$TE_LTR_log2, 2/3, na.rm = TRUE)
s_lr$grp <- factor(ifelse(s_lr$TE_LTR_log2 >= q_te, "High TE_LTR (Top 1/3)", "Low/Mid TE_LTR (Bottom 2/3)"),
                   levels = c("Low/Mid TE_LTR (Bottom 2/3)", "High TE_LTR (Top 1/3)"))
sf_a <- survfit(Surv(LFS_YEARS, LFS_STATUS) ~ grp, data = s_lr)
p_a <- 1 - pchisq(survdiff(Surv(LFS_YEARS, LFS_STATUS) ~ grp, data = s_lr)$chisq, df = 1)
km_a <- make_km(sf_a, levels(s_lr$grp))

p5a <- ggplot(km_a, aes(x = time, y = surv, color = group, fill = group)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.14, color = NA) +
  geom_step(linewidth = 1.05) +
  scale_color_manual(values = c("Low/Mid TE_LTR (Bottom 2/3)" = "#1F618D", "High TE_LTR (Top 1/3)" = "#C0392B")) +
  scale_fill_manual(values = c("Low/Mid TE_LTR (Bottom 2/3)" = "#1F618D", "High TE_LTR (Top 1/3)" = "#C0392B")) +
  coord_cartesian(ylim = c(0, 1.02), xlim = c(0, 7.5)) +
  labs(
    title = "A. Shiozawa LR-IPSS-M (n=56, LFS)",
    subtitle = sprintf("TE_LTR split (Log-rank p=%.4f; cont. adj-HR=2.77, p=0.023)", p_a),
    x = "Years", y = "Leukemia-Free Survival", color = NULL, fill = NULL
  ) +
  theme_pub(8.8) + theme(legend.position = "bottom")

# Panel B: Gerstung LR-IPSS-M (n=46) EMK median
g_lr <- gerst[gerst$is_ipssm_overlap == 0 & gerst$IPSSMcat_mean %in% lr_cats & is.finite(gerst$OS_YEARS) & gerst$OS_YEARS > 0, ]
g_lr$grp <- factor(ifelse(g_lr$SIG_EMK_Erythroid_Mega < median(g_lr$SIG_EMK_Erythroid_Mega), "Low EMK (Immature-skewed)", "High EMK (Erythroid-preserved)"),
                   levels = c("High EMK (Erythroid-preserved)", "Low EMK (Immature-skewed)"))
sf_b <- survfit(Surv(OS_YEARS, OS_STATUS) ~ grp, data = g_lr)
p_b <- 1 - pchisq(survdiff(Surv(OS_YEARS, OS_STATUS) ~ grp, data = g_lr)$chisq, df = 1)
km_b <- make_km(sf_b, levels(g_lr$grp))

p5b <- ggplot(km_b, aes(x = time, y = surv, color = group, fill = group)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.14, color = NA) +
  geom_step(linewidth = 1.05) +
  scale_color_manual(values = c("High EMK (Erythroid-preserved)" = "#1F618D", "Low EMK (Immature-skewed)" = "#C0392B")) +
  scale_fill_manual(values = c("High EMK (Erythroid-preserved)" = "#1F618D", "Low EMK (Immature-skewed)" = "#C0392B")) +
  coord_cartesian(ylim = c(0, 1.02), xlim = c(0, 7.5)) +
  labs(
    title = "B. Gerstung LR-IPSS-M (n=46, OS)",
    subtitle = sprintf("EMK median split (Log-rank p=%.4f)", p_b),
    x = "Years", y = "Overall Survival", color = NULL, fill = NULL
  ) +
  theme_pub(8.8) + theme(legend.position = "bottom")

# Panel C: TRIAGE-MDS GSE220518 LR-MDS (n=169) 2x2 Quadrant Risk Barplot (IMP x T-cell TIS)
triage$imp_hi <- triage$SIG_IMP_Immature_Stem >= median(triage$SIG_IMP_Immature_Stem)
triage$tis_lo <- triage$SIG_Tcell_Effector_TIS < median(triage$SIG_Tcell_Effector_TIS)
triage$quad <- ifelse(!triage$imp_hi & !triage$tis_lo, "Low IMP +\nHigh T-cell TIS\n(Favorable)",
               ifelse(triage$imp_hi & triage$tis_lo, "High IMP +\nLow T-cell TIS\n(Dual High-Risk)",
                      "Intermediate\n(Single Adverse)"))
triage$quad <- factor(triage$quad, levels = c("Low IMP +\nHigh T-cell TIS\n(Favorable)", "Intermediate\n(Single Adverse)", "High IMP +\nLow T-cell TIS\n(Dual High-Risk)"))

q_sum <- do.call(rbind, lapply(levels(triage$quad), function(q) {
  sub <- triage[triage$quad == q, ]
  ev <- sum(sub$y_prog == 1); nn <- nrow(sub)
  ci <- prop.test(ev, nn)$conf.int
  data.frame(quad = q, n = nn, events = ev, rate = 100 * ev / nn, lo = 100 * ci[1], hi = 100 * ci[2], stringsAsFactors = FALSE)
}))
q_sum$quad <- factor(q_sum$quad, levels = levels(triage$quad))
ft_q <- fisher.test(table(triage$quad, triage$y_prog))
p_trend <- prop.trend.test(q_sum$events, q_sum$n)$p.value
hl_sub <- triage[triage$quad != "Intermediate\n(Single Adverse)", ]
ft_hl <- fisher.test(table(droplevels(hl_sub$quad), hl_sub$y_prog))

p5c <- ggplot(q_sum, aes(x = quad, y = rate, fill = quad)) +
  geom_col(width = 0.56, alpha = 0.9) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0.16, linewidth = 0.65) +
  geom_text(aes(y = hi + 2.5, label = sprintf("%.1f%%\n(%d/%d)", rate, events, n)), size = 2.8, fontface = "bold", lineheight = 0.95) +
  scale_fill_manual(values = c("#1F618D", "#D68910", "#C0392B")) +
  coord_cartesian(ylim = c(0, max(q_sum$hi) + 14)) +
  labs(
    title = "C. TRIAGE-MDS LR-MDS (n=169, MDSp)",
    subtitle = sprintf("IMP + T-cell TIS (p_trend=%.4f; High vs Low OR=%.2f, p=%.3f)", p_trend, ft_hl$estimate, ft_hl$p.value),
    x = NULL, y = "Rapid Leukemia Progression Rate (%)"
  ) +
  theme_pub(8.8) + theme(legend.position = "none")

fig5 <- p5a | p5b | p5c
ggsave(file.path(fig_dir, "Fig5_LowerRisk_Occult_HighRisk_Spotlight.png"), fig5, width = 14.2, height = 4.9, dpi = 300)
ggsave(file.path(fig_dir, "Fig5_LowerRisk_Occult_HighRisk_Spotlight.pdf"), fig5, width = 14.2, height = 4.9)

cat(sprintf("ALL 5 PUBLICATION FIGURES POLISHED! TRIAGE p_trend=%.4f | High vs Low OR=%.2f (p=%.4f)\n", p_trend, ft_hl$estimate, ft_hl$p.value))
print(q_sum)
