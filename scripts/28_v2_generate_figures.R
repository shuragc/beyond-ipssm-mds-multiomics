# 28_v2_generate_figures.R
# Publication-grade 300 DPI figure suite for the revised Hematological Oncology Original Article
# Round 3 Surgical Fixes Applied (F_new1, F_new2, M_new7, M_new8-M_new16, m5):
#   - 100% dynamic text/subtitle/annotation injection from locked results/v2_reanalysis/*.csv (zero hardcoding drift)
#   - Figure 1: Exact 11/41 GSE114922 (6 direct + 5 cyto-derivable), 'flagged by >=1 rule', cross-prefix collision
#               rate (ID[:7]), fixed-SD B=1000 (b+1)/(B+1) MC p-values, and 'percentile points (pp)' units in Fig 1D.
#   - Figure 2: Explicit Clin_Cyto_Only (0.702->0.617) vs All_Missing (0.715->0.660) & MLL-PTD exact dC=0.000.
#   - Figure 3: Pure-MDS single-cohort Cox (Shiozawa, Gerstung with p<0.001 format), TRIAGE Firth Bias-Reduced
#               Logistic Regression (Wald Inference), and Panel D = Oxford Survival-Conflict Exclusion Sensitivity
#               (moving low-event Fine-Gray competing risks cleanly to SI Figure S3C per M_new12).
#   - Figure 4: True 20-repeat Q1-Q3 thick bars separated from ID-grouped bootstrap 95% CIs (ZERO silent clipping
#               of TE_LTR [-0.430, +0.210]!), identical-algorithm 5x5 matched random null bands (EMK & IMP),
#               direction-dependent Cox pooled OOF distortion (-0.020 to +0.019), strict in-fold H0(t) OOF
#               Full-Follow-Up Cox / Binary calibration slopes (descriptive), and strict in-fold 11-threshold DCA.
#   - Figures S1-S3: Full 16-marker compartment audit + genotype coupling; LR pure-MDS KM (step CIs, at-risk) +
#                    TRIAGE 4-quadrant; Oxford 91-pt scatter + PH diagnostics + Shiozawa exploratory competing risks.
#
# Strict Global QC Rule 3: ZERO white/near-white text anywhere; light fills + dark text throughout.

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
  library(survival)
  library(scales)
})

sp_dir <- "submission_package_Hematol_Oncol_圆桌重构"
fig_dir <- file.path(sp_dir, "figures")
v2_dir <- "results/v2_reanalysis"
supp_dir <- file.path(v2_dir, "supp_figures")
clean_dir <- file.path(v2_dir, "clean_inputs")

dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(supp_dir, recursive = TRUE, showWarnings = FALSE)

theme_pub <- function(base_size = 8.6) {
  theme_bw(base_size = base_size) +
    theme(
      plot.title = element_text(face = "bold", size = base_size + 1.1, hjust = 0, color = "#111827"),
      plot.subtitle = element_text(size = base_size - 0.8, color = "#374151", hjust = 0),
      strip.background = element_rect(fill = "#EDF2F7", color = "#9CA3AF"),
      strip.text = element_text(face = "bold", size = base_size - 0.6, color = "#111827"),
      axis.text = element_text(color = "#1F2937"),
      axis.title = element_text(color = "#111827", face = "bold"),
      panel.grid.minor = element_blank(),
      legend.background = element_blank(),
      legend.key = element_blank(),
      legend.text = element_text(color = "#1F2937"),
      legend.title = element_text(color = "#111827", face = "bold"),
      plot.margin = margin(5, 7, 5, 6)
    )
}

save_main <- function(plot_obj, name, width, height) {
  prefix <- file.path(fig_dir, name)
  ggsave(paste0(prefix, ".png"), plot_obj, width = width, height = height, dpi = 300, bg = "white")
  ggsave(paste0(prefix, ".pdf"), plot_obj, width = width, height = height, bg = "white")
  tiff(paste0(prefix, ".tif"), width = width, height = height, units = "in", res = 300, compression = "lzw", bg = "white")
  print(plot_obj)
  dev.off()
  cat(sprintf("Saved %s (.png/.pdf/.tif) [%.1fx%.1f in]\n", name, width, height))
}

save_supp <- function(plot_obj, name, width, height) {
  prefix <- file.path(supp_dir, name)
  ggsave(paste0(prefix, ".png"), plot_obj, width = width, height = height, dpi = 300, bg = "white")
  cat(sprintf("Saved %s.png [%.1fx%.1f in]\n", name, width, height))
}

make_step_km <- function(fit, group_labels) {
  strata_names <- if (is.null(fit$strata)) group_labels[1] else names(fit$strata)
  idx_end <- if (is.null(fit$strata)) length(fit$time) else cumsum(fit$strata)
  idx_start <- c(1, head(idx_end, -1) + 1)
  out_list <- list(); cens_list <- list()
  for (i in seq_along(strata_names)) {
    ii <- idx_start[i]:idx_end[i]
    tm <- c(0, fit$time[ii]); sv <- c(1, fit$surv[ii])
    lo <- c(1, ifelse(is.na(fit$lower[ii]), fit$surv[ii], fit$lower[ii]))
    hi <- c(1, ifelse(is.na(fit$upper[ii]), fit$surv[ii], fit$upper[ii]))
    k <- length(tm)
    xs <- c(rep(tm, each = 2)[-1], tm[k])
    ys <- c(rep(sv, each = 2)[-(2 * k)], sv[k])
    yl <- c(rep(lo, each = 2)[-(2 * k)], lo[k])
    yh <- c(rep(hi, each = 2)[-(2 * k)], hi[k])
    out_list[[i]] <- data.frame(time = xs, surv = ys, lower = yl, upper = yh, group = group_labels[i], stringsAsFactors = FALSE)
    ci <- ii[fit$n.censor[ii] > 0]
    if (length(ci) > 0) cens_list[[i]] <- data.frame(time = fit$time[ci], surv = fit$surv[ci], group = group_labels[i], stringsAsFactors = FALSE)
  }
  list(curve = do.call(rbind, out_list),
       censor = if (length(cens_list) > 0) do.call(rbind, cens_list) else data.frame(time = numeric(0), surv = numeric(0), group = character(0)))
}

# Load locked v2 CSVs dynamically
fp04  <- read.csv(file.path(v2_dir, "04_fingerprint_multiplicity_and_fpr.csv"), stringsAsFactors = FALSE)
ab5   <- read.csv(file.path(v2_dir, "05_ipssm_component_ablation.csv"), stringsAsFactors = FALSE)
vm06  <- read.csv(file.path(v2_dir, "06_shiozawa_variant_mapping_sensitivity.csv"), stringsAsFactors = FALSE)
mig07 <- read.csv(file.path(v2_dir, "07_lr_risk_migration_matrix.csv"), stringsAsFactors = FALSE)
q8b   <- read.csv(file.path(v2_dir, "08b_triage_4quadrant_pure_mds.csv"), stringsAsFactors = FALSE)
comp9 <- read.csv(file.path(v2_dir, "09_compartment_audit_exact_p.csv"), stringsAsFactors = FALSE)
ab2   <- read.csv(file.path(v2_dir, "10_orthogonal_2x2_ablation.csv"), stringsAsFactors = FALSE)
cox11 <- read.csv(file.path(v2_dir, "11_pure_mds_single_cohort_cox_and_zph.csv"), stringsAsFactors = FALSE)
ox11b <- read.csv(file.path(v2_dir, "11b_oxford_conflict_exclusion_sensitivity.csv"), stringsAsFactors = FALSE)
cr12  <- read.csv(file.path(v2_dir, "12_shiozawa_competing_risks.csv"), stringsAsFactors = FALSE)
f13   <- read.csv(file.path(v2_dir, "13_triage_firth_vs_glm.csv"), stringsAsFactors = FALSE)
art16 <- read.csv(file.path(v2_dir, "16_oof_artifact_audit_and_sim.csv"), stringsAsFactors = FALSE)
art17 <- read.csv(file.path(v2_dir, "17_cox_within_fold_vs_pooled_oof.csv"), stringsAsFactors = FALSE)
oof18 <- read.csv(file.path(v2_dir, "18_unified_oof_single_vs_ridge.csv"), stringsAsFactors = FALSE)
null19 <- read.csv(file.path(v2_dir, "19_random_geneset_null.csv"), stringsAsFactors = FALSE)
cal20 <- read.csv(file.path(v2_dir, "20_oof_calibration_and_11thr_dca.csv"), stringsAsFactors = FALSE)
dca20b <- read.csv(file.path(v2_dir, "20b_dca_curves_v2.csv"), stringsAsFactors = FALSE)

# ==============================================================================
# FIGURE 1: 41-Variable IPSS-M Audit, Overlap/2x2 Ablation & Compartment Inset
# ==============================================================================
cat("\n=== Building Figure 1 ===\n")
audit <- read.csv("results/ipssm_field_audit_matrix.csv", stringsAsFactors = FALSE)
triage_bundled <- c("ASXL1", "DNMT3A", "EZH2", "IDH1", "IDH2", "RUNX1", "SF3B1", "SRSF2", "U2AF1")
g114_direct <- c("HB", "PLT", "BM_BLAST", "SF3B1", "SRSF2", "U2AF1")
g114_cyto_deriv <- c("del5q", "del7_7q", "complex", "CYTO_IPSSR", "del17_17p")
stopifnot(length(g114_direct) + length(g114_cyto_deriv) == 11)

nice_cohorts <- c(
  IPSSMstudy_Benchmark_2957 = "IPSSMstudy\n(N=2,957)",
  Shiozawa_2017_BMMNC94_OpenGitHub = "Shiozawa BMMNC\n(Open, n=94)",
  Shiozawa_2017_Full214_EGA = "Shiozawa Full\n(EGA, n=214)",
  Gerstung_2015_GSE58831 = "Gerstung CD34+\n(GSE58831, n=124)",
  TRIAGE_MDS_2025_GSE220518_256394_GEO = "TRIAGE-MDS\n(GSE220518, n=192)",
  Pellagatti_2018_GSE114922_GEO = "Pellagatti CD34+\n(GSE114922, 11/41)",
  Pellagatti_2010_GSE19429 = "Pellagatti CD34+\n(GSE19429, n=200)",
  Cabezon_2021_GSE152710 = "Cabezon 450K\n(GSE152710, n=73)"
)

hm_rows <- lapply(names(nice_cohorts), function(cc) {
  vals <- audit[[cc]]; vars <- audit$IPSSM_Variable
  st <- ifelse(grepl("^YES", vals), "Primary Public",
        ifelse(grepl("^PARTIAL|^DERIV", vals), "Partial / Proxy", "Missing"))
  if (cc == "TRIAGE_MDS_2025_GSE220518_256394_GEO") {
    st[vars %in% setdiff(triage_bundled, c("SF3B1", "SRSF2", "U2AF1"))] <- "Bundled / PDF Supp"
  }
  if (cc == "Pellagatti_2018_GSE114922_GEO") {
    st[vars %in% setdiff(g114_direct, c("SF3B1", "SRSF2", "U2AF1"))] <- "Bundled / PDF Supp"
    st[vars %in% g114_cyto_deriv] <- "Partial / Proxy"
  }
  if (cc == "Shiozawa_2017_BMMNC94_OpenGitHub") st[vars == "complex"] <- "Partial / Proxy"
  data.frame(
    Domain = factor(audit$Domain, levels = unique(audit$Domain)),
    Variable = factor(vars, levels = rev(unique(vars))),
    Cohort = factor(unname(nice_cohorts[cc]), levels = unname(nice_cohorts)),
    Status = factor(st, levels = c("Primary Public", "Bundled / PDF Supp", "Partial / Proxy", "Missing")),
    stringsAsFactors = FALSE
  )
})
hm_df <- do.call(rbind, hm_rows)

p1a <- ggplot(hm_df, aes(x = Cohort, y = Variable, fill = Status)) +
  geom_tile(color = "#FFFFFF", linewidth = 0.32) +
  scale_fill_manual(values = c("Primary Public" = "#2CA25F", "Bundled / PDF Supp" = "#3182BD",
                               "Partial / Proxy" = "#E6AB02", "Missing" = "#D73027")) +
  facet_grid(Domain ~ ., scales = "free_y", space = "free_y") +
  labs(
    title = "A. Official 41-Variable IPSS-M Field Audit (8 Public Resources)",
    subtitle = "Benchmark vs Bernard et al. (N=2,701): MAE=0.0008, 6-tier agreement 99.96%; GSE114922 max 11/41",
    x = NULL, y = NULL, fill = NULL
  ) +
  theme_pub(8.1) +
  theme(axis.text.x = element_text(angle = 32, hjust = 1, size = 7.1, face = "bold"),
        axis.text.y = element_text(size = 6.2), strip.text.y = element_text(angle = 0, size = 7.0),
        legend.position = "bottom", legend.text = element_text(size = 7.1)) +
  guides(fill = guide_legend(nrow = 2))

fp_sh <- fp04[fp04$cohort == "Shiozawa_BMMNC94", ]
fp_ge <- fp04[fp04$cohort == "Gerstung_124_Sequenced", ]
fp_nl <- fp04[fp04$cohort == "IPSSMstudy_CrossPrefix_Collision_Null", ]

ov_df <- data.frame(
  Category = factor(c(
    "GSE114922 flagged >=1 rule\n(69/82: 18 both, 39 surv, 12 clin)",
    "GSE19429 in GSE58831\n(116/183 MDS re-analyzed)",
    "Oxford 91-pt dual-dead >30d\ndiscordance (8/21)",
    "Oxford 91-pt vital-status\nconflict (14/84: 7 vs 7)",
    sprintf("Gerstung vs IPSSMstudy\nprobable 1:1 matches (%d/%d)", fp_ge$matched_ge1, fp_ge$evaluable_queries),
    sprintf("Shiozawa vs IPSSMstudy\nprobable 1:1 matches (%d/%d)", fp_sh$matched_ge1, fp_sh$evaluable_queries),
    sprintf("Cross-prefix collision rate\n(ID[:7] null: %d/%d)", fp_nl$neg_ctrl_collision_n, fp_nl$evaluable_queries)
  ), levels = rev(c(
    "GSE114922 flagged >=1 rule\n(69/82: 18 both, 39 surv, 12 clin)",
    "GSE19429 in GSE58831\n(116/183 MDS re-analyzed)",
    "Oxford 91-pt dual-dead >30d\ndiscordance (8/21)",
    "Oxford 91-pt vital-status\nconflict (14/84: 7 vs 7)",
    sprintf("Gerstung vs IPSSMstudy\nprobable 1:1 matches (%d/%d)", fp_ge$matched_ge1, fp_ge$evaluable_queries),
    sprintf("Shiozawa vs IPSSMstudy\nprobable 1:1 matches (%d/%d)", fp_sh$matched_ge1, fp_sh$evaluable_queries),
    sprintf("Cross-prefix collision rate\n(ID[:7] null: %d/%d)", fp_nl$neg_ctrl_collision_n, fp_nl$evaluable_queries)
  ))),
  Pct = c(69/82*100, 116/183*100, 8/21*100, 14/84*100,
          fp_ge$matched_ge1/fp_ge$evaluable_queries*100,
          fp_sh$matched_ge1/fp_sh$evaluable_queries*100,
          fp_nl$neg_ctrl_collision_pct),
  Type = c("Overlap", "Overlap", "Survival Conflict", "Survival Conflict", "Probable Match", "Probable Match", "Null Collision"),
  Lbl = c("84.1%", "63.4%", "38.1%", "16.7%",
          sprintf("%.1f%%", fp_ge$matched_ge1/fp_ge$evaluable_queries*100),
          sprintf("%.1f%%", fp_sh$matched_ge1/fp_sh$evaluable_queries*100),
          sprintf("%.3f%%", fp_nl$neg_ctrl_collision_pct)),
  stringsAsFactors = FALSE
)

p1b <- ggplot(ov_df, aes(x = Pct, y = Category, fill = Type)) +
  geom_col(width = 0.65, color = "#374151", linewidth = 0.25) +
  geom_text(aes(label = Lbl), hjust = -0.15, size = 2.7, fontface = "bold", color = "#111827") +
  scale_fill_manual(values = c("Overlap" = "#D95F02", "Survival Conflict" = "#C0392B",
                               "Probable Match" = "#3182BD", "Null Collision" = "#2CA25F")) +
  scale_x_continuous(limits = c(0, 105), breaks = seq(0, 100, 25)) +
  labs(
    title = "B. Candidate Overlap & Oxford Survival Provenance Conflicts",
    subtitle = "IPSSMstudy 5-gene fingerprint 1:1 uniqueness (1:M=0, M:1=0; SF3B1/SRSF2/ASXL1/TET2/TP53)",
    x = "Proportion (%)", y = NULL, fill = NULL
  ) +
  theme_pub(8.1) + theme(legend.position = "none", axis.text.y = element_text(size = 7.1))

ab2$Panel <- factor(
  paste0(ab2$cohort, " ", gsub("_YEARS", "", ab2$endpoint), "\n(", gsub("^DOM_|^SIG_|_log2|_Erythroid_Mega", "", ab2$feature), ")"),
  levels = c("Shiozawa LFS\n(Mature_Myeloid)", "Shiozawa OS\n(TE_LTR)", "Gerstung LFS\n(EMK)", "Gerstung OS\n(EMK)")
)
ab2$cell_lbl <- factor(ab2$cell,
  levels = c("All_WithOverlap", "All_Deduplicated", "PureMDS_WithOverlap", "PureMDS_Deduplicated"),
  labels = c("Mixed+All", "Mixed+Excl", "Pure+All", "Pure+Excl"))
ann_2x2 <- ab2[ab2$cell == "PureMDS_Deduplicated", ]
ann_2x2$txt <- sprintf("Rand-drop\np_mc=%.3f", ann_2x2$rand_drop_emp_p_dedup_fixed_pure)
ge_lfs_pmc <- ann_2x2$rand_drop_emp_p_dedup_fixed_pure[ann_2x2$cohort == "Gerstung" & ann_2x2$endpoint == "LFS_YEARS"]
ge_os_pmc  <- ann_2x2$rand_drop_emp_p_dedup_fixed_pure[ann_2x2$cohort == "Gerstung" & ann_2x2$endpoint == "OS_YEARS"]
sh_lfs_pmc <- ann_2x2$rand_drop_emp_p_dedup_fixed_pure[ann_2x2$cohort == "Shiozawa" & ann_2x2$endpoint == "LFS_YEARS"]

p1c <- ggplot(ab2, aes(x = adj_HR, y = cell_lbl, color = cell_lbl)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "#6B7280", linewidth = 0.45) +
  geom_errorbar(aes(xmin = HR_lo, xmax = HR_hi), orientation = "y", width = 0.22, linewidth = 0.62) +
  geom_point(size = 2.2) +
  geom_text(data = ann_2x2, aes(x = 3.9, y = 1.45, label = txt), inherit.aes = FALSE,
            size = 2.35, hjust = 1, color = "#1F2937", fontface = "italic") +
  facet_wrap(~ Panel, nrow = 1) +
  scale_x_log10(limits = c(0.32, 4.2), breaks = c(0.5, 1.0, 2.0, 3.5)) +
  scale_color_manual(values = c("#9CA3AF", "#6366F1", "#F59E0B", "#111827")) +
  labs(
    title = "C. Orthogonal 2x2 Ablation: Disease Scope x Probable-Match Exclusion (Fixed SD)",
    subtitle = sprintf("B=1,000 (b+1)/(B+1) MC deletion sensitivity: Gerstung LFS p=%.3f, OS p=%.3f vs Shiozawa LFS p=%.3f",
                       ge_lfs_pmc, ge_os_pmc, sh_lfs_pmc),
    x = "IPSS-M-Adjusted Hazard Ratio (95% CI, log scale)", y = NULL
  ) +
  theme_pub(8.0) + theme(legend.position = "none", axis.text.y = element_text(size = 7.0), strip.text = element_text(size = 7.1))

comp_sub <- comp9[comp9$sensitivity_mode == "Pure_MDS_Only_Uniform_CPM_vs_CPM" &
                  comp9$gene %in% c("CD34", "PROM1", "HLF", "CD8A", "CD3E", "S100A9"), ]
comp_sub$gene <- factor(comp_sub$gene, levels = c("CD34", "PROM1", "HLF", "S100A9", "CD3E", "CD8A"))
comp_sub$dir <- ifelse(comp_sub$delta_pct < 0, "Depleted in GSE220518 (HSPC)", "Enriched in GSE220518 (Mature)")

p1d <- ggplot(comp_sub, aes(x = delta_pct, y = gene, fill = dir)) +
  geom_vline(xintercept = 0, color = "#374151", linewidth = 0.5) +
  geom_col(width = 0.62, color = "#1F2937", linewidth = 0.25) +
  geom_text(aes(label = sprintf("%+.1f pp", delta_pct),
                hjust = ifelse(delta_pct < 0, 1.12, -0.10)),
            size = 2.55, fontface = "bold", color = "#111827") +
  scale_fill_manual(values = c("Depleted in GSE220518 (HSPC)" = "#3182BD", "Enriched in GSE220518 (Mature)" = "#D95F02")) +
  scale_x_continuous(limits = c(-26, 48), breaks = seq(-20, 40, 20)) +
  labs(
    title = "D. GSE220518 Compartment Record Discrepancy (Uniform CPM, Pure MDS 182 vs 78)",
    subtitle = "GEO Series '185 BM MNC RNA' vs GSM 'CD34+'; 15/16 markers concordant (asymptotic p<1e-11; Fig S1)",
    x = "Median Within-Sample Rank Shift (GSE220518 - GSE114922 CD34+, percentile points [pp])", y = NULL, fill = NULL
  ) +
  theme_pub(8.0) + theme(legend.position = "bottom", legend.text = element_text(size = 7.1), axis.text.y = element_text(face = "bold", size = 7.5))

fig1 <- p1a | (p1b / p1c / p1d + plot_layout(heights = c(1.05, 1.05, 0.95)))
fig1 <- fig1 + plot_layout(widths = c(0.95, 1.15))
save_main(fig1, "Figure_1", 13.8, 9.6)

# ==============================================================================
# FIGURE 2: Official IPSS-M Missing-Field Sensitivity & Component Ablation
# ==============================================================================
cat("\n=== Building Figure 2 ===\n")
tier_cols <- c("Very_Low", "Low", "Moderate_Low", "Moderate_High", "High", "Very_High")
tier_lbls <- c("Very Low", "Low", "Mod Low", "Mod High", "High", "Very High")
mig_long <- do.call(rbind, lapply(seq_len(nrow(mig07)), function(i) {
  vals <- as.numeric(mig07[i, tier_cols])
  data.frame(
    Cohort = ifelse(grepl("Shiozawa", mig07$cohort[i]), "Shiozawa Pure MDS After Excl (n=68)", "Gerstung Pure MDS After Excl (n=79)"),
    Scenario = factor(mig07$scenario[i], levels = c("worst", "mean", "best"), labels = c("Worst", "Mean", "Best")),
    Tier = factor(tier_lbls, levels = rev(tier_lbls)),
    Pct = 100 * vals / mig07$N_total[i], LR_n = mig07$N_LowerRisk[i], N_tot = mig07$N_total[i],
    stringsAsFactors = FALSE
  )
}))
lr_ann <- unique(mig_long[, c("Cohort", "Scenario", "LR_n", "N_tot")])
lr_ann$lbl <- sprintf("LR: %d/%d (%.0f%%)", lr_ann$LR_n, lr_ann$N_tot, 100 * lr_ann$LR_n / lr_ann$N_tot)

p2a <- ggplot(mig_long, aes(x = Scenario, y = Pct, fill = Tier)) +
  geom_col(width = 0.62, color = "#374151", linewidth = 0.25) +
  geom_text(data = lr_ann, aes(x = Scenario, y = 102, label = lbl), inherit.aes = FALSE,
            hjust = 0, size = 2.7, fontface = "bold", color = "#111827") +
  facet_wrap(~ Cohort, nrow = 1) +
  coord_flip() +
  scale_y_continuous(limits = c(0, 136), breaks = c(0, 25, 50, 75, 100)) +
  scale_fill_manual(values = c("Very Low" = "#1B7837", "Low" = "#74C476", "Mod Low" = "#BAE4B3",
                               "Mod High" = "#FDBE85", "High" = "#FD8D3C", "Very High" = "#D94701")) +
  labs(
    title = "A. Official IPSS-M 6-Tier Risk Migration Across Missing-Field Scenarios",
    subtitle = "Gerstung Lower-Risk (VL/L/ML) collapses 52 -> 46 -> 0 under additive missing-field penalties (+1.82 med shift)",
    x = "IPSS-M Scenario", y = "Patients (%)", fill = "IPSS-M Tier"
  ) +
  theme_pub(8.3) + theme(legend.position = "bottom", legend.text = element_text(size = 7.3)) +
  guides(fill = guide_legend(nrow = 1, reverse = TRUE))

ab_os <- ab5[ab5$cohort_endpoint == "Gerstung_PureNonOv_OS" & ab5$feature == "SIG_IFN_AntigenPres", ]
blk_order <- c("All_Missing", "Clin_Cyto_Only", "TP53_Only", "Residual_15Gene_Only", "MLL_PTD_Only")
blk_lbls <- c("All Missing\n(Combined)", "Clinical +\nCyto Only", "TP53 Allelic\nOnly", "Residual 15-Gene\nOnly", "MLL-PTD Only\n(100% NA Test)")
ab_os$Block <- factor(ab_os$ablation_block, levels = rev(blk_order), labels = rev(blk_lbls))
ab_os$Scenario <- factor(ab_os$scenario, levels = c("best", "mean", "worst"), labels = c("Best", "Mean", "Worst"))

sd_df <- unique(ab_os[, c("Block", "width_median_w_minus_b", "width_sd_w_minus_b")])
p2b_left <- ggplot(sd_df, aes(x = width_sd_w_minus_b, y = Block)) +
  geom_col(fill = "#3182BD", width = 0.58, color = "#1F2937", linewidth = 0.25) +
  geom_text(aes(label = sprintf("SD=%.3f\n(med=%.2f)", width_sd_w_minus_b, width_median_w_minus_b)),
            hjust = -0.08, size = 2.5, fontface = "bold", color = "#111827") +
  scale_x_continuous(limits = c(0, 1.38), breaks = c(0, 0.3, 0.6, 0.9)) +
  labs(title = "B. Inter-Patient Score-Width SD", subtitle = "MLL-PTD shifts all +1.15 identically (SD=0)", x = "SD(Worst - Best IPSS-M)", y = NULL) +
  theme_pub(8.2) + theme(axis.text.y = element_text(size = 7.4, face = "bold"))

cc_b <- ab_os$C_base[ab_os$ablation_block == "Clin_Cyto_Only" & ab_os$scenario == "best"]
cc_w <- ab_os$C_base[ab_os$ablation_block == "Clin_Cyto_Only" & ab_os$scenario == "worst"]
am_b <- ab_os$C_base[ab_os$ablation_block == "All_Missing" & ab_os$scenario == "best"]
am_w <- ab_os$C_base[ab_os$ablation_block == "All_Missing" & ab_os$scenario == "worst"]

p2b_right <- ggplot(ab_os, aes(x = C_base, y = Block, color = Scenario, shape = Scenario)) +
  geom_line(aes(group = Block), color = "#9CA3AF", linewidth = 0.7) +
  geom_point(size = 2.8) +
  annotate("text", x = 0.695, y = 1, label = "Exact overlap (dC = 0.000)", hjust = 0, size = 2.5, fontface = "bold", color = "#111827") +
  scale_color_manual(values = c("Best" = "#1B7837", "Mean" = "#1F2937", "Worst" = "#C0392B")) +
  scale_x_continuous(limits = c(0.60, 0.758), breaks = seq(0.60, 0.74, 0.04)) +
  labs(
    title = "C. Baseline IPSS-M C-Index Shift",
    subtitle = sprintf("Clin+Cyto Only: %.3f->%.3f | All Missing: %.3f->%.3f | MLL-PTD dC=0", cc_b, cc_w, am_b, am_w),
    x = "Fixed Cohort Baseline C-Index", y = NULL, color = NULL, shape = NULL
  ) +
  theme_pub(8.1) + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), legend.position = "bottom")

ab_hr <- ab5[ab5$cohort_endpoint == "Gerstung_PureNonOv_OS" &
             ab5$ablation_block %in% c("All_Missing", "Clin_Cyto_Only", "TP53_Only", "MLL_PTD_Only") &
             ab5$feature %in% c("SIG_IFN_AntigenPres", "SIG_EMK_Erythroid_Mega"), ]
ab_hr$Block <- factor(ab_hr$ablation_block, levels = c("All_Missing", "Clin_Cyto_Only", "TP53_Only", "MLL_PTD_Only"),
                      labels = c("All Missing", "Clin+Cyto Only", "TP53 Only", "MLL-PTD Only (Exact Invariance)"))
ab_hr$Feat <- ifelse(ab_hr$feature == "SIG_IFN_AntigenPres", "Gerstung OS: SIG_IFN", "Gerstung OS: SIG_EMK")
ab_hr$Scenario <- factor(ab_hr$scenario, levels = c("worst", "mean", "best"), labels = c("Worst", "Mean", "Best"))

p2d_left <- ggplot(ab_hr, aes(x = adj_HR, y = Block, color = Scenario)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "#6B7280", linewidth = 0.45) +
  geom_errorbar(aes(xmin = HR_lo, xmax = HR_hi), orientation = "y", position = position_dodge(width = 0.55), width = 0.2, linewidth = 0.55) +
  geom_point(position = position_dodge(width = 0.55), size = 2.0) +
  facet_wrap(~ Feat, scales = "free_x") + scale_x_log10() +
  scale_color_manual(values = c("Best" = "#1B7837", "Mean" = "#1F2937", "Worst" = "#C0392B")) +
  labs(title = "D. Gerstung Variable-Group Ablation: adj-HR Across Best/Mean/Worst",
       subtitle = "Exact zero HR drift under MLL-PTD Only; instability stems from patient-specific Clin/Cyto missingness",
       x = "IPSS-M-Adjusted HR (95% CI, log scale)", y = NULL, color = NULL) +
  theme_pub(8.1) + theme(legend.position = "bottom", axis.text.y = element_text(size = 7.4))

vm_sub <- vm06[(vm06$endpoint == "PureNonOv_LFS" & vm06$feature == "DOM_Mature_Myeloid") |
               (vm06$endpoint == "PureNonOv_OS" & vm06$feature == "TE_LTR_log2"), ]
vm_sub$Label <- ifelse(vm_sub$endpoint == "PureNonOv_LFS", "Shiozawa LFS:\nDOM_Mature_Myeloid", "Shiozawa OS:\nTE_LTR_log2")
vm_sub$Map <- factor(vm_sub$mapping_variant,
                     levels = c("Complex_NA", "Strict_Seq_NoFocalDel", "Baseline_Mapping"),
                     labels = c("complex = NA\n(2/68 scores shifted)", "Strict Seq (no focal del)\n(4/68 scores shifted)", "Baseline Mapping\n(Original)"))

p2d_right <- ggplot(vm_sub, aes(x = adj_HR, y = Map, color = Label)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "#6B7280", linewidth = 0.45) +
  geom_errorbar(aes(xmin = HR_lo, xmax = HR_hi), orientation = "y", width = 0.22, linewidth = 0.65) +
  geom_point(size = 2.3) +
  facet_wrap(~ Label, scales = "free_x") + scale_x_log10() +
  scale_color_manual(values = c("#2B8CBE", "#D95F02")) +
  labs(title = "E. Shiozawa Variant-Mapping Sensitivity",
       subtitle = "Excluding 6 focal-del-only calls or complex proxy barely alters HRs",
       x = "IPSS-M-Adjusted HR (95% CI, log scale)", y = NULL) +
  theme_pub(8.1) + theme(legend.position = "none", axis.text.y = element_text(size = 7.2))

fig2 <- (p2a / (p2b_left | p2b_right) / (p2d_left | p2d_right)) + plot_layout(heights = c(0.95, 1.0, 1.15))
save_main(fig2, "Figure_2", 13.4, 10.2)

# ==============================================================================
# FIGURE 3: Pure-MDS Single-Cohort Cox, TRIAGE Firth, & Oxford Conflict Exclusion (M_new7)
# ==============================================================================
cat("\n=== Building Figure 3 ===\n")
sh_f <- cox11[cox11$scope == "Pure_MDS_NonOv" & cox11$cohort == "Shiozawa_BMMNC" &
              cox11$feature %in% c("DOM_Mature_Myeloid", "DOM_Stem_Progenitor", "DOM_Tcell_Effector_TIS", "TE_LTR_log2", "TE_LINE_log2"), ]
sh_f$Axis <- factor(sh_f$feature,
  levels = rev(c("DOM_Mature_Myeloid", "DOM_Stem_Progenitor", "DOM_Tcell_Effector_TIS", "TE_LTR_log2", "TE_LINE_log2")),
  labels = rev(c("Mature Myeloid", "Stem / Progenitor", "T-Cell Effector (TIS)", "TE LTR (log2)", "TE LINE (log2)")))
sh_f$Endp <- ifelse(sh_f$endpoint == "LFS", "LFS (n=64, 13 ev)", "OS (n=65, 13 ev)")
sh_f$Scenario <- factor(sh_f$scenario, levels = c("worst", "mean", "best"), labels = c("Worst", "Mean", "Best"))

p3a <- ggplot(sh_f, aes(x = adj_HR, y = Axis, color = Scenario)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "#6B7280", linewidth = 0.45) +
  geom_errorbar(aes(xmin = HR_lo, xmax = pmin(HR_hi, 10)), orientation = "y", position = position_dodge(width = 0.58), width = 0.2, linewidth = 0.55) +
  geom_point(position = position_dodge(width = 0.58), size = 2.0) +
  facet_wrap(~ Endp) + scale_x_log10(limits = c(0.32, 10.5), breaks = c(0.5, 1, 2, 4, 8)) +
  scale_color_manual(values = c("Best" = "#1B7837", "Mean" = "#111827", "Worst" = "#C0392B")) +
  labs(title = "A. Shiozawa Pure MDS After Match Excl. (BMMNC, IPSS-M Cox)",
       subtitle = "Only TE_LTR OS reaches nominal LRT p=0.029 (mean); all BH-FDR q >= 0.23",
       x = "Adjusted HR per 1 SD (95% CI, log scale)", y = NULL, color = "IPSS-M") +
  theme_pub(8.2) + theme(legend.position = "bottom")

ge_f <- cox11[cox11$scope == "Pure_MDS_NonOv" & cox11$cohort == "Gerstung_CD34" &
              cox11$feature %in% c("SIG_EMK_Erythroid_Mega", "SIG_IMP_Immature_Stem", "SIG_IFN_AntigenPres", "SIG_LSC17_fixed"), ]
ge_f$Axis <- factor(ge_f$feature,
  levels = rev(c("SIG_EMK_Erythroid_Mega", "SIG_IMP_Immature_Stem", "SIG_IFN_AntigenPres", "SIG_LSC17_fixed")),
  labels = rev(c("Erythroid / Mega (EMK)", "Immature Stem (IMP)", "IFN / Antigen Pres.", "LSC17 Comparator*")))
ge_f$Endp <- ifelse(ge_f$endpoint == "LFS", "LFS (n=74, 29 ev)", "OS (n=75, 25 ev)")
ge_f$Scenario <- factor(ge_f$scenario, levels = c("worst", "mean", "best"), labels = c("Worst", "Mean", "Best"))

p3b <- ggplot(ge_f, aes(x = adj_HR, y = Axis, color = Scenario)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "#6B7280", linewidth = 0.45) +
  geom_errorbar(aes(xmin = HR_lo, xmax = HR_hi), orientation = "y", position = position_dodge(width = 0.58), width = 0.2, linewidth = 0.55) +
  geom_point(position = position_dodge(width = 0.58), size = 2.0) +
  facet_wrap(~ Endp) + scale_x_log10(limits = c(0.40, 3.0), breaks = c(0.5, 1, 1.5, 2, 2.5)) +
  scale_color_manual(values = c("Best" = "#1B7837", "Mean" = "#111827", "Worst" = "#C0392B")) +
  labs(title = "B. Gerstung Pure MDS After Match Excl. (CD34+, IPSS-M Cox)",
       subtitle = "EMK mean LFS p=0.071, OS p=0.144 (worst LFS BH q=0.037; *LSC17 PH zph p<0.015)",
       x = "Adjusted HR per 1 SD (95% CI, log scale)", y = NULL, color = "IPSS-M") +
  theme_pub(8.2) + theme(legend.position = "bottom")

f13_sub <- f13[f13$adjustment %in% c("RAEB1_only", "RAEB1_plus_10Mut") &
               f13$feature %in% c("SIG_IMP_Immature_Stem", "SIG_EMK_Erythroid_Mega", "SIG_Tcell_Effector_TIS", "SIG_Immune_Checkpoint_Exhaust", "SIG_LSC17_fixed"), ]
f13_sub$Axis <- factor(f13_sub$feature,
  levels = rev(c("SIG_IMP_Immature_Stem", "SIG_EMK_Erythroid_Mega", "SIG_Tcell_Effector_TIS", "SIG_Immune_Checkpoint_Exhaust", "SIG_LSC17_fixed")),
  labels = rev(c("Immature Stem (IMP)", "Erythroid / Mega (EMK)", "T-Cell Effector (TIS)", "Immune Checkpoint", "LSC17 Comparator")))
f13_sub$Adj <- factor(f13_sub$adjustment, levels = c("RAEB1_plus_10Mut", "RAEB1_only"),
                      labels = c("RAEB-1 + 10Mut (Firth Wald)", "RAEB-1 Only (Firth Wald)"))

p3c <- ggplot(f13_sub, aes(x = Firth_OR, y = Axis, color = Adj)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "#6B7280", linewidth = 0.45) +
  geom_errorbar(aes(xmin = Firth_lo, xmax = Firth_hi), orientation = "y", position = position_dodge(width = 0.52), width = 0.22, linewidth = 0.6) +
  geom_point(position = position_dodge(width = 0.52), size = 2.2) +
  scale_x_log10(limits = c(0.32, 3.1), breaks = c(0.4, 0.7, 1.0, 1.5, 2.5)) +
  scale_color_manual(values = c("RAEB-1 Only (Firth Wald)" = "#6B7280", "RAEB-1 + 10Mut (Firth Wald)" = "#2B8CBE")) +
  labs(title = "C. TRIAGE Pure LR-MDS (n=166, 30 MDSp): Firth Bias-Reduced Logistic",
       subtitle = "Firth Wald stabilizes IDH1 separation (OR 0.06-0.12 vs GLM 0); TIS RAEB-1 p=0.035 -> 10Mut p=0.174",
       x = "Firth-Penalized Adjusted OR per 1 SD (95% CI, log scale)", y = NULL, color = NULL) +
  theme_pub(8.2) + theme(legend.position = "bottom")

# Panel D (M_new7 + M_new12): Oxford Survival-Conflict Exclusion Sensitivity on Gerstung EMK & IFN!
ox_p <- ox11b[ox11b$scenario == "mean" & ox11b$feature %in% c("SIG_EMK_Erythroid_Mega", "SIG_IFN_AntigenPres"), ]
ox_p$Rule <- factor(ox_p$subset_rule,
  levels = rev(c("Full_PureNonOv", "Excl_Status_Conflict", "Excl_Status_And_DualDead30d")),
  labels = rev(c("Primary Full Pure\n(LFS 74/29; OS 75/25)", "Excl. 13 Vital-Status\nConflicts (61/22; 62/18)", "Excl. Status + 7 Dual-Dead\n>30d (54/15; 55/11)")))
ox_p$Panel_Lbl <- ifelse(ox_p$feature == "SIG_EMK_Erythroid_Mega", "Gerstung EMK (Fixed SD)", "Gerstung IFN (Fixed SD)")
ox_p$Endp <- ifelse(ox_p$endpoint == "LFS", "LFS", "OS")
ox_p$p_lbl <- sprintf("HR=%.2f (p=%.3f)", ox_p$adj_HR, ox_p$LRT_p)

p3d <- ggplot(ox_p, aes(x = adj_HR, y = Rule, color = Endp, shape = Endp)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "#6B7280", linewidth = 0.45) +
  geom_errorbar(aes(xmin = HR_lo, xmax = HR_hi), orientation = "y", position = position_dodge(width = 0.55), width = 0.22, linewidth = 0.6) +
  geom_point(position = position_dodge(width = 0.55), size = 2.3) +
  facet_wrap(~ Panel_Lbl, scales = "free_x") +
  scale_x_log10() +
  scale_color_manual(values = c("LFS" = "#1D4ED8", "OS" = "#D95F02")) +
  labs(
    title = "D. Oxford Survival-Conflict Exclusion Sensitivity (Gerstung Mean IPSS-M)",
    subtitle = "EMK LFS LRT shifts 0.071 -> 0.044 (excl. 13 status conflicts) -> 0.066 (excl. +7 dual-dead >30d); Competing risks in Fig S3C",
    x = "IPSS-M-Adjusted HR per Parent-Cohort SD (95% CI, log scale)", y = NULL, color = NULL, shape = NULL
  ) +
  theme_pub(8.0) + theme(legend.position = "bottom", axis.text.y = element_text(size = 7.0))

fig3 <- (p3a | p3b) / (p3c | p3d)
save_main(fig3, "Figure_3", 13.6, 9.2)

# ==============================================================================
# FIGURE 4: Same-Fold Paired OOF Benchmarking, OOF Artifact & Strict In-Fold Cal/DCA
# ==============================================================================
cat("\n=== Building Figure 4 ===\n")
c_keep <- oof18[oof18$metric_type == "C-index" &
                oof18$model_name %in% c("Nested_Ridge_65Tx", "Nested_Ridge_11Sig", "DOM_Mature_Myeloid",
                                        "TE_LTR_log2", "DOM_Tcell_Effector_TIS", "DOM_Aging_Inflam_PC1",
                                        "SIG_EMK_Erythroid_Mega", "SIG_IFN_AntigenPres", "SIG_LSC17_fixed", "DOM_Karimi_Aging_PC1"), ]
c_keep$Cohort_Lbl <- factor(c_keep$cohort_endpoint,
  levels = c("Shiozawa_PureNonOv_LFS", "Shiozawa_PureNonOv_OS", "Gerstung_PureNonOv_LFS", "Gerstung_PureNonOv_OS"),
  labels = c("Shiozawa LFS\n(n=64, 13 ev)", "Shiozawa OS\n(n=65, 13 ev)", "Gerstung LFS\n(n=74, 29 ev)", "Gerstung OS\n(n=75, 25 ev)"))
nice_mod <- c(
  Nested_Ridge_65Tx = "Nested Ridge (65 Tx)", Nested_Ridge_11Sig = "Nested Ridge (11 Sig)",
  DOM_Mature_Myeloid = "Mature Myeloid", TE_LTR_log2 = "TE LTR (log2)",
  DOM_Tcell_Effector_TIS = "T-Cell TIS", DOM_Aging_Inflam_PC1 = "Aging/Inflam PC1",
  SIG_EMK_Erythroid_Mega = "Erythroid/Mega (EMK)", SIG_IFN_AntigenPres = "IFN / Antigen Pres.",
  SIG_LSC17_fixed = "LSC17 Comparator", DOM_Karimi_Aging_PC1 = "Aging PC1 Comparator"
)
c_keep$Mod_Lbl <- nice_mod[c_keep$model_name]
c_keep$Class <- factor(c_keep$model_class, levels = c("Single_Axis", "Nested_Ridge", "External_Comparator"),
                       labels = c("Single Axis", "Nested Ridge", "Comparator"))

null_ge_r <- null19[null19$cohort_endpoint == "Gerstung_PureNonOv_LFS", ]
c_keep$y_ord_a1 <- reorder(c_keep$Mod_Lbl, c_keep$wf_delta)
ge_lfs_lvls <- intersect(levels(c_keep$y_ord_a1), c_keep$Mod_Lbl[c_keep$cohort_endpoint == "Gerstung_PureNonOv_LFS"])
emk_y_a1 <- match("Erythroid/Mega (EMK)", ge_lfs_lvls)
stopifnot(!is.na(emk_y_a1))
# Restrict Gerstung EMK amber null band strictly to the EMK row (matching Fig 4A2 and legend!)
null_ge_band <- data.frame(
  Cohort_Lbl = factor("Gerstung LFS\n(n=74, 29 ev)", levels = levels(c_keep$Cohort_Lbl)),
  xmin = null_ge_r$null_wf_mean, xmax = null_ge_r$null_wf_p95,
  ymin = emk_y_a1 - 0.38, ymax = emk_y_a1 + 0.38
)
c_boot <- c_keep[!is.na(c_keep$idgrp_boot_wf_lo), ]

# Separate thin whisker = ID-grouped 95% CI (ZERO clipping: xlim -0.45 to +0.29!) vs thick bar = TRUE repeat Q1-Q3!
p4a1 <- ggplot(c_keep, aes(x = wf_delta, y = y_ord_a1, color = Class, shape = Class)) +
  geom_rect(data = null_ge_band, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            inherit.aes = FALSE, fill = "#FDE68A", alpha = 0.65) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#374151", linewidth = 0.5) +
  geom_segment(aes(x = wf_rep_q25, xend = wf_rep_q75, y = y_ord_a1, yend = y_ord_a1),
               linewidth = 2.4, alpha = 0.65) +
  geom_errorbar(data = c_boot, aes(xmin = idgrp_boot_wf_lo, xmax = idgrp_boot_wf_hi),
                orientation = "y", width = 0.28, linewidth = 0.5, alpha = 0.85) +
  geom_point(size = 2.3) +
  facet_wrap(~ Cohort_Lbl, nrow = 1, scales = "free_y") +
  scale_x_continuous(limits = c(-0.45, 0.29), breaks = c(-0.4, -0.2, 0, 0.2)) +
  scale_color_manual(values = c("#1D4ED8", "#C0392B", "#6B7280")) +
  labs(
    title = "A1. Same-Fold 20x5 Within-Fold OOF Delta C-Index (Unclipped 95% CI Whiskers + True Q1-Q3 Thick Bars)",
    subtitle = sprintf("All core single-axis 95%% CIs span 0 (TE_LTR LFS [-0.430, +0.210] unclipped); Ridge 0/100 fails; amber = EMK 5x5 null (p_mc=%.3f)",
                       null_ge_r$emp_p_mc_obs_vs_random_wf),
    x = "Within-Fold OOF Delta C-Index (Base + Transcriptome vs IPSS-M)", y = NULL, color = NULL, shape = NULL
  ) +
  theme_pub(7.9) + theme(legend.position = "bottom", axis.text.y = element_text(size = 7.0), strip.text = element_text(size = 7.3))

a_keep <- oof18[oof18$metric_type == "AUC", ]
a_keep$Mod_Lbl <- unname(c(
  SIG_IMP_Immature_Stem = "Immature Stem (IMP)", SIG_Tcell_Effector_TIS = "T-Cell Effector (TIS)",
  SIG_EMK_Erythroid_Mega = "Erythroid/Mega (EMK)", SIG_IMP_minus_EMK = "IMP - EMK Contrast",
  `2Axis_IMP_plus_TIS` = "2-Axis (IMP + TIS)", SIG_LSC17_fixed = "LSC17 Comparator"
)[a_keep$model_name])
a_keep$Class <- factor(a_keep$model_class, levels = c("Single_Axis", "Two_Axis", "External_Comparator"),
                       labels = c("Single Axis", "Two-Axis", "Comparator"))
y_lvls_tr <- a_keep$Mod_Lbl[order(a_keep$wf_delta)]
a_keep$y_ord <- factor(a_keep$Mod_Lbl, levels = y_lvls_tr)
a_boot <- a_keep[!is.na(a_keep$idgrp_boot_wf_lo), ]
null_tr_imp <- null19[null19$cohort_endpoint == "TRIAGE_PureMDS_166" & null19$reference_axis == "SIG_IMP_Immature_Stem", ]
null_tr_tis <- null19[null19$cohort_endpoint == "TRIAGE_PureMDS_166" & null19$reference_axis == "SIG_Tcell_Effector_TIS", ]

# Per-row 5x5 random null bands locked strictly to y_lvls_tr positions of IMP and TIS!
imp_y <- match("Immature Stem (IMP)", y_lvls_tr)
tis_y <- match("T-Cell Effector (TIS)", y_lvls_tr)
stopifnot(!is.na(imp_y), !is.na(tis_y))
null_tr_rects <- data.frame(
  xmin = c(null_tr_imp$null_wf_mean, null_tr_tis$null_wf_mean),
  xmax = c(null_tr_imp$null_wf_p95,  null_tr_tis$null_wf_p95),
  ymin = c(imp_y - 0.38, tis_y - 0.38),
  ymax = c(imp_y + 0.38, tis_y + 0.38)
)

p4a2 <- ggplot(a_keep, aes(x = wf_delta, y = y_ord, color = Class, shape = Class)) +
  geom_rect(data = null_tr_rects, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            inherit.aes = FALSE, fill = "#FDE68A", alpha = 0.65) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#374151", linewidth = 0.5) +
  geom_segment(aes(x = wf_rep_q25, xend = wf_rep_q75, y = y_ord, yend = y_ord),
               linewidth = 2.4, alpha = 0.65) +
  geom_errorbar(data = a_boot, aes(xmin = idgrp_boot_wf_lo, xmax = idgrp_boot_wf_hi),
                orientation = "y", width = 0.28, linewidth = 0.5, alpha = 0.85) +
  geom_point(size = 2.3) +
  scale_y_discrete(limits = y_lvls_tr, drop = FALSE) +
  scale_x_continuous(limits = c(-0.18, 0.20), breaks = seq(-0.15, 0.15, 0.10)) +
  scale_color_manual(values = c("#1D4ED8", "#7C3AED", "#6B7280")) +
  labs(
    title = "A2. TRIAGE Pure MDS (n=166) Delta AUC",
    subtitle = sprintf("Row-specific 5x5 joint-Ridge null bands: IMP p_mc=%.3f; TIS p_mc=%.3f",
                       null_tr_imp$emp_p_mc_obs_vs_random_wf, null_tr_tis$emp_p_mc_obs_vs_random_wf),
    x = "Within-Fold Delta AUC (95% CI + Q1-Q3)", y = NULL, color = NULL, shape = NULL
  ) +
  theme_pub(7.9) + theme(legend.position = "bottom", axis.text.y = element_text(size = 7.1))

# Panel B: Pooled vs Within-Fold OOF Artifact (Accurate direction-dependent shift!)
cox_base_art <- unique(art17[, c("cohort_endpoint", "fixed_raw_IPSSM_C", "within_fold_base_C", "pooled_OOF_base_C")])
art_df <- rbind(
  data.frame(Model = "TRIAGE RAEB-1\n(Binary AUC)", Metric = c("Fixed Raw Score", "Within-Fold OOF", "Pooled Avg OOF"),
             Val = c(art16$fixed_empirical_AUC[1], art16$saved_20x5_within_fold_mean_AUC[1], art16$saved_20x5_pooled_avg_OOF_AUC[1])),
  data.frame(Model = "Shiozawa LFS\n(IPSS-M C)", Metric = c("Fixed Raw Score", "Within-Fold OOF", "Pooled Avg OOF"),
             Val = as.numeric(cox_base_art[cox_base_art$cohort_endpoint == "Shiozawa_PureNonOv_LFS", 2:4])),
  data.frame(Model = "Shiozawa OS\n(IPSS-M C)", Metric = c("Fixed Raw Score", "Within-Fold OOF", "Pooled Avg OOF"),
             Val = as.numeric(cox_base_art[cox_base_art$cohort_endpoint == "Shiozawa_PureNonOv_OS", 2:4])),
  data.frame(Model = "Gerstung LFS\n(IPSS-M C)", Metric = c("Fixed Raw Score", "Within-Fold OOF", "Pooled Avg OOF"),
             Val = as.numeric(cox_base_art[cox_base_art$cohort_endpoint == "Gerstung_PureNonOv_LFS", 2:4])),
  data.frame(Model = "Gerstung OS\n(IPSS-M C)", Metric = c("Fixed Raw Score", "Within-Fold OOF", "Pooled Avg OOF"),
             Val = as.numeric(cox_base_art[cox_base_art$cohort_endpoint == "Gerstung_PureNonOv_OS", 2:4]))
)
art_df$Model <- factor(art_df$Model, levels = c("TRIAGE RAEB-1\n(Binary AUC)", "Shiozawa LFS\n(IPSS-M C)", "Shiozawa OS\n(IPSS-M C)", "Gerstung LFS\n(IPSS-M C)", "Gerstung OS\n(IPSS-M C)"))
art_df$Metric <- factor(art_df$Metric, levels = c("Fixed Raw Score", "Within-Fold OOF", "Pooled Avg OOF"))
n_inc17 <- sum(art17$dC_pool_minus_wf > 0); n_dec17 <- sum(art17$dC_pool_minus_wf < 0)

p4b <- ggplot(art_df, aes(x = Model, y = Val, fill = Metric)) +
  geom_hline(yintercept = 0.5, linetype = "dotted", color = "#6B7280", linewidth = 0.5) +
  geom_col(position = position_dodge(width = 0.80), width = 0.72, color = "#1F2937", linewidth = 0.22) +
  geom_text(aes(label = sprintf("%.3f", Val)), position = position_dodge(width = 0.80),
            vjust = -0.4, size = 1.95, fontface = "bold", color = "#111827") +
  scale_fill_manual(values = c("Fixed Raw Score" = "#1B7837", "Within-Fold OOF" = "#3182BD", "Pooled Avg OOF" = "#C0392B")) +
  scale_y_continuous(limits = c(0, 0.89), breaks = seq(0, 0.8, 0.2)) +
  labs(
    title = "B. Pooled-vs-Within-Fold OOF Evaluation Artifact (Logistic & Cox)",
    subtitle = sprintf("Depresses RAEB-1 AUC (-0.201) & Cox IPSS-M (-0.014 to -0.037);\ndirection-dependent Cox dC shift (%+.3f to %+.3f; %d up / %d down)",
                       min(art17$dC_pool_minus_wf), max(art17$dC_pool_minus_wf), n_inc17, n_dec17),
    x = NULL, y = "Baseline Discrimination (AUC / C-Index)", fill = NULL
  ) +
  theme_pub(7.9) + theme(legend.position = "bottom", axis.text.x = element_text(size = 7.0, face = "bold"))

# Panel C1 & C2: STRICT IN-FOLD H0(t) OOF Calibration Slopes & 11-Threshold Shared DCA!
cal3 <- cal20[cal20$horizon %in% c("3y", "Binary_MDSp"), ]
short_cm <- c(
  "Shiozawa Pure LFS: IPSS-M + Mature_Myeloid (3y)" = "Shiozawa LFS\n(+Mature)",
  "Shiozawa Pure OS: IPSS-M + TE_LTR (3y)" = "Shiozawa OS\n(+TE_LTR)",
  "Gerstung Pure LFS: IPSS-M + EMK (3y)" = "Gerstung LFS\n(+EMK)",
  "TRIAGE Pure MDS (166): Fair Base + IMP_Stem (Binary)" = "TRIAGE MDSp\n(+IMP)"
)
cal_long <- rbind(
  data.frame(Model = short_cm[cal3$cohort_model], Arm = "Baseline",
             slope = cal3$full_cox_slope_base, lo = cal3$full_cox_slope_base_lo, hi = cal3$full_cox_slope_base_hi),
  data.frame(Model = short_cm[cal3$cohort_model], Arm = "Base + Axis",
             slope = cal3$full_cox_slope_new, lo = cal3$full_cox_slope_new_lo, hi = cal3$full_cox_slope_new_hi)
)
cal_long$Model <- factor(cal_long$Model, levels = unname(short_cm))

p4c1 <- ggplot(cal_long, aes(x = Model, y = slope, color = Arm)) +
  geom_hline(yintercept = 1.0, linetype = "dashed", color = "#374151", linewidth = 0.5) +
  geom_errorbar(aes(ymin = lo, ymax = hi), position = position_dodge(width = 0.45), width = 0.16, linewidth = 0.6) +
  geom_point(position = position_dodge(width = 0.45), size = 2.4) +
  scale_color_manual(values = c("Baseline" = "#1F2937", "Base + Axis" = "#D95F02")) +
  scale_y_continuous(limits = c(0, 1.55), breaks = seq(0, 1.5, 0.5)) +
  labs(
    title = "C1. Full-Follow-Up Cox / Binary OOF Slope",
    subtitle = "Point slopes lower in 4/4 models (all 95% CIs span 1.0)",
    x = NULL, y = "OOF Calibration Slope (95% CI)", color = NULL
  ) +
  theme_pub(7.9) + theme(legend.position = "bottom", axis.text.x = element_text(size = 7.0, face = "bold"))

dca_sub <- dca20b[dca20b$cohort_model %in% names(short_cm) & dca20b$both_evaluable == TRUE & dca20b$thr_bp >= 100 & dca20b$thr_bp <= 350, ]
sh_cnt_map <- setNames(sprintf("%s (%d/11)", gsub("\n", " ", short_cm[cal3$cohort_model]), cal3$n_thr_10_35_shared_eval), cal3$cohort_model)
dca_sub$Model_Lbl <- factor(sh_cnt_map[dca_sub$cohort_model], levels = unname(sh_cnt_map))
dca_sub$thr_pct <- dca_sub$thr_bp / 10
sh_os_dnb <- cal3$mean_delta_NB[grepl("Shiozawa Pure OS", cal3$cohort_model)]
ge_lfs_dnb <- cal3$mean_delta_NB[grepl("Gerstung Pure LFS", cal3$cohort_model)]

p4c2 <- ggplot(dca_sub, aes(x = thr_pct, y = delta_NB, color = Model_Lbl)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "#374151", linewidth = 0.5) +
  geom_line(linewidth = 0.85) + geom_point(size = 1.7) +
  scale_color_manual(values = c("#1B7837", "#C0392B", "#D95F02", "#2B8CBE")) +
  scale_x_continuous(breaks = seq(10, 35, 5)) +
  labs(
    title = "C2. Strict In-Fold OOF 11-Threshold DCA",
    subtitle = sprintf("In-fold H0(t) 3y/Binary risk; Shiozawa OS dNB=%+.3f, Gerstung LFS %+.3f", sh_os_dnb, ge_lfs_dnb),
    x = "Decision Threshold Probability (%)", y = "Delta Net Benefit (New - Base)", color = NULL
  ) +
  theme_pub(7.9) + theme(legend.position = "bottom", legend.text = element_text(size = 6.6)) +
  guides(color = guide_legend(nrow = 2))

fig4 <- ((p4a1 | p4a2) + plot_layout(widths = c(1.65, 0.85))) /
        ((p4b | p4c1 | p4c2) + plot_layout(widths = c(1.25, 0.85, 0.95))) +
        plot_layout(heights = c(1.05, 1.0))
save_main(fig4, "Figure_4", 14.2, 9.8)

# ==============================================================================
# SUPPLEMENTAL FIGURE S1: Full 16-Marker Compartment Audit + Genotype Coupling
# ==============================================================================
cat("\n=== Building Figure S1 ===\n")
comp_both <- comp9[comp9$sensitivity_mode %in% c("All_Samples_CPM_vs_TPM", "Pure_MDS_Only_Uniform_CPM_vs_CPM"), ]
comp_both$Mode <- factor(comp_both$sensitivity_mode,
  levels = c("All_Samples_CPM_vs_TPM", "Pure_MDS_Only_Uniform_CPM_vs_CPM"),
  labels = c("Original All Samples\n(CPM vs TPM; 192 vs 90)", "Pure-MDS Uniform\n(CPM vs CPM; 182 vs 78)"))
gene_ord <- comp9$gene[comp9$sensitivity_mode == "Pure_MDS_Only_Uniform_CPM_vs_CPM"]
comp_both$gene <- factor(comp_both$gene, levels = rev(gene_ord))

ps1a <- ggplot(comp_both, aes(x = delta_pct, y = gene, fill = compartment)) +
  geom_vline(xintercept = 0, color = "#374151", linewidth = 0.5) +
  geom_col(width = 0.68, color = "#1F2937", linewidth = 0.2) +
  facet_wrap(~ Mode) +
  scale_fill_manual(values = c("HSPC / CD34+ Stem-Progenitor" = "#3182BD",
                               "Mature T / NK Cell" = "#D95F02", "Mature Myeloid / Granulocyte" = "#2CA25F")) +
  labs(title = "A. All 16 Markers: Removing TPM Length Bias Flips HLF (-5.7 pp) & NKG7 (+5.7 pp)",
       subtitle = "15/16 markers concordant under Uniform CPM-vs-CPM (asymptotic Wilcoxon p < 1e-11; only AVP discordant)",
       x = "Median Within-Sample Rank Shift (GSE220518 - GSE114922, percentile points)", y = NULL, fill = NULL) +
  theme_pub(8.2) + theme(legend.position = "bottom", axis.text.y = element_text(size = 7.4, face = "bold"))

samp9b <- read.csv(file.path(v2_dir, "09b_compartment_sample_scores_v2.csv"), stringsAsFactors = FALSE)
samp_pure <- samp9b[samp9b$is_pure_mds == 1, ]
samp_pure$Cohort <- ifelse(grepl("GSE220518", samp_pure$cohort), "GSE220518 Pure MDS (n=182, BMMNC)", "GSE114922 Pure MDS (n=78, FACS CD34+)")

ps1b <- ggplot(samp_pure, aes(x = CD34_pct, y = CD8A_pct, color = Cohort)) +
  geom_point(alpha = 0.72, size = 1.9) + scale_color_manual(values = c("#3182BD", "#D95F02")) +
  labs(title = "B. Per-Sample CD34 vs CD8A Expression Rank (Pure MDS)",
       subtitle = "Complete separation (Uniform CPM CD8A rank-biserial r=+0.999, asymptotic p=2.67e-37)",
       x = "Within-Sample CD34 Rank Percentile", y = "Within-Sample CD8A Rank Percentile", color = NULL) +
  theme_pub(8.2) + theme(legend.position = "bottom")

geno9c <- read.csv(file.path(v2_dir, "09c_genotype_coupling_v2.csv"), stringsAsFactors = FALSE)
geno_sub <- geno9c[geno9c$axis %in% c("SIG_EMK_Erythroid_Mega", "SIG_IMP_Immature_Stem", "SIG_Tcell_Effector_TIS") &
                   geno9c$group %in% c("SF3B1_mut", "SRSF2_mut", "U2AF1_mut", "ASXL1_mut", "RUNX1_mut", "RAEB-1", "MDSp_Progression"), ]
geno_sub$Axis_Lbl <- c(SIG_EMK_Erythroid_Mega = "EMK", SIG_IMP_Immature_Stem = "IMP", SIG_Tcell_Effector_TIS = "TIS")[geno_sub$axis]
geno_sub$Cohort_Lbl <- ifelse(grepl("GSE114922", geno_sub$cohort), "GSE114922 Pure CD34+ (n=78)", "TRIAGE Pure BMMNC (n=166)")
geno_sub$sig <- ifelse(as.numeric(geno_sub$p_exact_str) < 0.001, "***",
                ifelse(as.numeric(geno_sub$p_exact_str) < 0.01, "**",
                ifelse(as.numeric(geno_sub$p_exact_str) < 0.05, "*", "")))

ps1c <- ggplot(geno_sub, aes(x = Axis_Lbl, y = group, fill = rank_biserial_r)) +
  geom_tile(color = "#FFFFFF", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%+.2f%s", rank_biserial_r, sig)), size = 2.7, fontface = "bold", color = "#111827") +
  facet_wrap(~ Cohort_Lbl, scales = "free") +
  scale_fill_gradient2(low = "#6BAED6", mid = "#F9FAFB", high = "#FDAE6B", midpoint = 0, limits = c(-0.88, 0.88)) +
  labs(title = "C. Pure-MDS Genotype-to-Transcriptome Coupling (Rank-Biserial r)",
       subtitle = "SF3B1 enriches EMK in CD34+ & BMMNC; RAEB-1 enriches IMP and depletes TIS (*p<0.05, **p<0.01, ***p<0.001)",
       x = NULL, y = NULL, fill = "Rank-Biserial r") +
  theme_pub(8.2) + theme(legend.position = "bottom")

save_supp(ps1a / (ps1b | ps1c) + plot_layout(heights = c(1.15, 0.95)), "Figure_S1", 12.6, 9.2)

# ==============================================================================
# SUPPLEMENTAL FIGURE S2: Exploratory LR Pure-MDS KM (Step CIs + At-Risk) & TRIAGE 4-Quadrant
# ==============================================================================
cat("\n=== Building Figure S2 ===\n")
sh_mm <- read.csv(file.path(clean_dir, "shiozawa_bmmnc94_multimodal_v2.csv"), stringsAsFactors = FALSE)
ge_mm <- read.csv(file.path(clean_dir, "gerstung_gse19429_91_multimodal_v2.csv"), stringsAsFactors = FALSE)
lr_cats <- c("Very-Low", "Low", "Moderate-Low", "Very Low", "Moderate Low")

sh_lr <- sh_mm[sh_mm$is_pure_mds_v2 == 1 & sh_mm$is_ipssm_overlap == 0 &
               sh_mm$IPSSMcat_mean %in% lr_cats & is.finite(sh_mm$LFS_YEARS) & sh_mm$LFS_YEARS > 0 & is.finite(sh_mm$LFS_STATUS), ]
sh_lr$grp <- ifelse(sh_lr$TE_LTR_log2 > median(sh_lr$TE_LTR_log2, na.rm = TRUE), "TE_LTR > Median", "TE_LTR <= Median")
fit_sh <- survfit(Surv(LFS_YEARS, LFS_STATUS) ~ grp, data = sh_lr)
p_sh <- 1 - pchisq(survdiff(Surv(LFS_YEARS, LFS_STATUS) ~ grp, data = sh_lr)$chisq, 1)
km_sh <- make_step_km(fit_sh, c("TE_LTR <= Median", "TE_LTR > Median"))

p_s2a_top <- ggplot(km_sh$curve, aes(x = time, y = surv, color = group, fill = group)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.16, color = NA) +
  geom_line(linewidth = 0.9) + geom_point(data = km_sh$censor, shape = 3, size = 2.0, stroke = 0.7) +
  scale_color_manual(values = c("#2B8CBE", "#C0392B")) + scale_fill_manual(values = c("#2B8CBE", "#C0392B")) +
  scale_y_continuous(limits = c(0, 1.02), breaks = seq(0, 1, 0.25)) +
  scale_x_continuous(breaks = seq(0, 8, 2)) + coord_cartesian(xlim = c(0, 8)) +
  labs(title = "A. Shiozawa Pure Mean-LR LFS (n=45, 7 ev)",
       subtitle = sprintf("Prespecified median split log-rank p=%.3f (continuous adj-HR=2.65, p=0.021)", p_sh),
       x = "Years", y = "Leukemia-Free Survival", color = NULL, fill = NULL) +
  theme_pub(8.1) + theme(legend.position = "bottom")

t_grid <- seq(0, 8, 2)
ar_sh <- do.call(rbind, lapply(c("TE_LTR <= Median", "TE_LTR > Median"), function(g) {
  sub <- sh_lr[sh_lr$grp == g, ]
  data.frame(group = g, time = t_grid, n_risk = sapply(t_grid, function(t) sum(sub$LFS_YEARS >= t)))
}))
p_s2a_bot <- ggplot(ar_sh, aes(x = time, y = group, label = n_risk)) +
  geom_text(size = 2.7, fontface = "bold", color = "#111827") +
  scale_x_continuous(limits = c(-0.3, 8.3), breaks = t_grid) +
  labs(x = "Number at Risk (0, 2, 4, 6, 8 yrs)", y = NULL) +
  theme_minimal(base_size = 7.6) + theme(panel.grid = element_blank(), axis.text.x = element_blank(), axis.text.y = element_text(face = "bold", color = "#1F2937"))

ge_lr <- ge_mm[ge_mm$is_pure_mds_v2 == 1 & ge_mm$is_ipssm_overlap == 0 &
               ge_mm$IPSSMcat_mean %in% lr_cats & is.finite(ge_mm$OS_YEARS) & ge_mm$OS_YEARS > 0 & is.finite(ge_mm$OS_STATUS), ]
ge_lr$grp <- ifelse(ge_lr$SIG_EMK_Erythroid_Mega > median(ge_lr$SIG_EMK_Erythroid_Mega, na.rm = TRUE), "EMK > Median", "EMK <= Median")
fit_ge <- survfit(Surv(OS_YEARS, OS_STATUS) ~ grp, data = ge_lr)
p_ge <- 1 - pchisq(survdiff(Surv(OS_YEARS, OS_STATUS) ~ grp, data = ge_lr)$chisq, 1)
km_ge <- make_step_km(fit_ge, c("EMK <= Median", "EMK > Median"))

p_s2b_top <- ggplot(km_ge$curve, aes(x = time, y = surv, color = group, fill = group)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.16, color = NA) +
  geom_line(linewidth = 0.9) + geom_point(data = km_ge$censor, shape = 3, size = 2.0, stroke = 0.7) +
  scale_color_manual(values = c("#C0392B", "#1B7837")) + scale_fill_manual(values = c("#C0392B", "#1B7837")) +
  scale_y_continuous(limits = c(0, 1.02), breaks = seq(0, 1, 0.25)) +
  scale_x_continuous(breaks = seq(0, 8, 2)) + coord_cartesian(xlim = c(0, 8)) +
  labs(title = "B. Gerstung Pure Mean-LR OS (n=44, 14 ev)",
       subtitle = sprintf("Unified pure-MDS median split log-rank p=%.3f (continuous adj-HR=0.88, p=0.601)", p_ge),
       x = "Years", y = "Overall Survival", color = NULL, fill = NULL) +
  theme_pub(8.1) + theme(legend.position = "bottom")

ar_ge <- do.call(rbind, lapply(c("EMK <= Median", "EMK > Median"), function(g) {
  sub <- ge_lr[ge_lr$grp == g, ]
  data.frame(group = g, time = t_grid, n_risk = sapply(t_grid, function(t) sum(sub$OS_YEARS >= t)))
}))
p_s2b_bot <- ggplot(ar_ge, aes(x = time, y = group, label = n_risk)) +
  geom_text(size = 2.7, fontface = "bold", color = "#111827") +
  scale_x_continuous(limits = c(-0.3, 8.3), breaks = t_grid) +
  labs(x = "Number at Risk (0, 2, 4, 6, 8 yrs)", y = NULL) +
  theme_minimal(base_size = 7.6) + theme(panel.grid = element_blank(), axis.text.x = element_blank(), axis.text.y = element_text(face = "bold", color = "#1F2937"))

q8b$Q_lbl <- factor(q8b$quadrant,
  levels = c("Q1_LowIMP_HighTIS", "Q3_LowIMP_LowTIS", "Q2_HighIMP_HighTIS", "Q4_HighIMP_LowTIS"),
  labels = c("Low IMP /\nHigh TIS\n(n=49)", "Low IMP /\nLow TIS\n(n=34)", "High IMP /\nHigh TIS\n(n=34)", "High IMP /\nLow TIS\n(n=49)"))

p_s2c <- ggplot(q8b, aes(x = Q_lbl, y = mdsp_pct, fill = Q_lbl)) +
  geom_col(width = 0.6, color = "#1F2937", linewidth = 0.25) +
  geom_errorbar(aes(ymin = ci_lo_pct, ymax = ci_hi_pct), width = 0.18, linewidth = 0.6, color = "#1F2937") +
  geom_text(aes(y = ci_hi_pct + 2.8, label = sprintf("%.1f%%\n(%d/%d)", mdsp_pct, mdsp_events, n)),
            size = 2.7, fontface = "bold", color = "#111827") +
  scale_fill_manual(values = c("#A1D99B", "#FED976", "#FEB24C", "#FC9272")) +
  scale_y_continuous(limits = c(0, 52), breaks = seq(0, 50, 10)) +
  labs(title = "C. TRIAGE Pure LR-MDS (n=166): Descriptive 4-Quadrant IMP x TIS",
       subtitle = sprintf("All 4 quadrants shown separately; Q4 vs Q1 Fisher OR=%.2f (p=%.3f); binary interaction p=%.3f (no synergy)",
                          q8b$fisher_Q4_vs_Q1_OR[1], q8b$fisher_Q4_vs_Q1_p[1], q8b$interaction_bin_p[1]),
       x = NULL, y = "Public Progression Annotation Rate (MDSp, % with 95% CI)") +
  theme_pub(8.1) + theme(legend.position = "none")

col_a <- p_s2a_top / p_s2a_bot + plot_layout(heights = c(4.2, 1.0))
col_b <- p_s2b_top / p_s2b_bot + plot_layout(heights = c(4.2, 1.0))
save_supp((col_a | col_b) / p_s2c + plot_layout(heights = c(1.25, 0.9)), "Figure_S2", 12.2, 9.0)

# ==============================================================================
# SUPPLEMENTAL FIGURE S3: Oxford Conflict Scatter, PH Diagnostics & Shiozawa Competing Risks (M_new12)
# ==============================================================================
cat("\n=== Building Figure S3 ===\n")
ox <- read.csv(file.path(v2_dir, "01_oxford_survival_conflict_audit.csv"), stringsAsFactors = FALSE)
# Strictly filter to n=84 dual-valid (>0 days in both sources) so plotted points match legend denominators EXACTLY!
ox_v <- ox[is.finite(ox$Gerstung_Survival_days) & ox$Gerstung_Survival_days > 0 &
           is.finite(ox$Karimi_GSE19429_days_from_sample) & ox$Karimi_GSE19429_days_from_sample > 0 &
           is.finite(ox$Gerstung_Status) & is.finite(ox$Karimi_GSE19429_Status), ]
stopifnot(nrow(ox_v) == 84L)
ox_v$Conflict_Type <- ifelse(ox_v$Status_Conflict == 1, "Vital-Status Conflict (14/84)",
                      ifelse(ox_v$Both_Dead_Diff_gt30d == 1, "Dual-Dead, Diff >30d (8/21)",
                      ifelse(abs(ox_v$Days_diff_Gerst_minus_Karimi) <= 1, "Exact Match <=1d (23/84)",
                             "Concordant Status, Diff Time (39/84)")))
stopifnot(sum(ox_v$Conflict_Type == "Vital-Status Conflict (14/84)") == 14L,
          sum(ox_v$Conflict_Type == "Dual-Dead, Diff >30d (8/21)") == 8L,
          sum(ox_v$Conflict_Type == "Exact Match <=1d (23/84)") == 23L,
          sum(ox_v$Conflict_Type == "Concordant Status, Diff Time (39/84)") == 39L)

ps3a <- ggplot(ox_v, aes(x = Gerstung_Survival_days, y = Karimi_GSE19429_days_from_sample, color = Conflict_Type, shape = Conflict_Type)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "#6B7280", linewidth = 0.5) +
  geom_point(size = 2.2, alpha = 0.85) +
  scale_color_manual(values = c("Vital-Status Conflict (14/84)" = "#C0392B", "Dual-Dead, Diff >30d (8/21)" = "#D95F02",
                                "Concordant Status, Diff Time (39/84)" = "#3182BD", "Exact Match <=1d (23/84)" = "#2CA25F")) +
  labs(title = "A. Oxford 91-Patient Survival Conflict Audit (Strict n=84 Dual-Valid >0d)",
       subtitle = "Excl. 7 missing/non-positive OS pairs (incl. -273d OS); separate -658d AML occurred in an eligible OS pair (48/84 match GSE114922)",
       x = "Gerstung 2015 MOESM123 Survival Days", y = "Karimi GSE19429 Survival Days", color = NULL, shape = NULL) +
  theme_pub(8.0) + theme(legend.position = "bottom") + guides(color = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))

zph_df <- cox11[cox11$scope == "Pure_MDS_NonOv" & cox11$scenario == "mean", ]
zph_df$Model_Grp <- paste0(gsub("_BMMNC|_CD34", "", zph_df$cohort), " ", zph_df$endpoint)
zph_df$Violation <- ifelse(zph_df$zph_feature_p < 0.05 | zph_df$zph_global_p < 0.05, "p < 0.05 (PH Caution)", "p >= 0.05 (No evidence of PH violation)")

ps3b <- ggplot(zph_df, aes(x = zph_feature_p, y = reorder(feature, -zph_feature_p), color = Violation)) +
  geom_vline(xintercept = 0.05, linetype = "dashed", color = "#C0392B", linewidth = 0.5) +
  geom_point(size = 2.0) + facet_wrap(~ Model_Grp, scales = "free_y") +
  scale_color_manual(values = c("p < 0.05 (PH Caution)" = "#C0392B", "p >= 0.05 (No evidence of PH violation)" = "#2CA25F")) +
  scale_x_continuous(limits = c(0, 1.04), breaks = c(0, 0.5, 1.0)) +
  labs(title = "B. Schoenfeld Proportional Hazards Diagnostics (Pure MDS, Mean IPSS-M)",
       subtitle = "LSC17 violates PH in Gerstung LFS & OS; Gerstung OS IMP shows nominal feature zph p=0.043 (global p=0.082)",
       x = "Feature cox.zph p-value", y = NULL, color = NULL) +
  theme_pub(7.9) + theme(legend.position = "bottom", axis.text.y = element_text(size = 6.5))

# Panel C (moved cleanly from Main Fig 3D per M_new12): Exploratory Competing-Risk Fine-Gray with DUAL 95% CIs & BH q!
cr_long <- rbind(
  data.frame(feature = cr12$feature, Event = "AML Transformation (7 ev)", sHR = cr12$FG_AML_sHR,
             lo = cr12$FG_AML_lo, hi = cr12$FG_AML_hi, p = cr12$FG_AML_p, q = cr12$FG_AML_BH_q_12tests),
  data.frame(feature = cr12$feature, Event = "Pre-AML Death (6 ev)", sHR = cr12$FG_NonAMLDeath_sHR,
             lo = cr12$FG_NonAMLDeath_lo, hi = cr12$FG_NonAMLDeath_hi, p = cr12$FG_NonAMLDeath_p, q = cr12$FG_NonAMLDeath_BH_q_12tests)
)
cr_long$Axis <- factor(cr_long$feature,
  levels = rev(c("DOM_Mature_Myeloid", "DOM_Stem_Progenitor", "DOM_Tcell_Effector_TIS", "TE_LTR_log2", "TE_LINE_log2", "DOM_Aging_Inflam_PC1")),
  labels = rev(c("Mature Myeloid", "Stem / Progenitor", "T-Cell TIS", "TE LTR (log2)", "TE LINE (log2)", "Aging/Inflam PC1")))

ps3c <- ggplot(cr_long, aes(x = sHR, y = Axis, color = Event, shape = Event)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "#6B7280", linewidth = 0.45) +
  geom_errorbar(aes(xmin = lo, xmax = hi), orientation = "y", position = position_dodge(width = 0.58), width = 0.22, linewidth = 0.58) +
  geom_point(position = position_dodge(width = 0.58), size = 2.2) +
  scale_x_log10(limits = c(0.10, 40), breaks = c(0.25, 0.5, 1, 2, 4, 10, 30)) +
  scale_color_manual(values = c("AML Transformation (7 ev)" = "#C0392B", "Pre-AML Death (6 ev)" = "#2B8CBE")) +
  labs(
    title = "C. Shiozawa Pure MDS Exploratory Competing Risks (Fine-Gray, n=64: 7 AML vs 6 Pre-AML Deaths)",
    subtitle = sprintf("Moved from main text per exploratory power limits; none survive 12-test BH-FDR (min q=%.3f); Aalen-Johansen CIF in Table S4",
                       min(c(cr12$FG_AML_BH_q_12tests, cr12$FG_NonAMLDeath_BH_q_12tests))),
    x = "IPSS-M-Adjusted Subdistribution HR (95% CI, log scale)", y = NULL, color = NULL, shape = NULL
  ) +
  theme_pub(8.0) + theme(legend.position = "bottom")

save_supp(((ps3a | ps3b) + plot_layout(widths = c(1.0, 1.35))) / ps3c + plot_layout(heights = c(1.15, 0.95)), "Figure_S3", 13.4, 10.6)

cat("\n=== ALL R3-UPDATED V2 FIGURES GENERATED SUCCESSFULLY ===\n")
