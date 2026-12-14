# 10_plot_prototype_validation.R
# Generates 3 clean, publication-style diagnostic PNG figures for the Beyond IPSS-M prototype validation.

suppressPackageStartupMessages({
  library(ggplot2)
  library(survival)
})

fig_dir <- "results/prototype_validation/figures"
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# Load result tables
base_df <- read.csv("results/prototype_validation/01_ipssm_baseline_performance.csv", stringsAsFactors = FALSE)
s_lfs <- read.csv("results/prototype_validation/02_shiozawa_nonov87_LFS_single_domains.csv", stringsAsFactors = FALSE)
s_os <- read.csv("results/prototype_validation/02c_shiozawa_nonov87_OS_single_domains.csv", stringsAsFactors = FALSE)
g_os <- read.csv("results/prototype_validation/03_gerstung_nonov87_OS_single_signatures.csv", stringsAsFactors = FALSE)
g_lfs <- read.csv("results/prototype_validation/03c_gerstung_pure_nonov81_LFS_single_signatures.csv", stringsAsFactors = FALSE)
ridge_df <- read.csv("results/prototype_validation/04_nested_cv_multifeature_ridge.csv", stringsAsFactors = FALSE)

shio <- read.csv("data/processed/modeling/shiozawa_bmmnc94_multimodal.csv", stringsAsFactors = FALSE)
gerst <- read.csv("data/processed/modeling/gerstung_gse19429_91_multimodal.csv", stringsAsFactors = FALSE)

# ==============================================================================
# FIGURE 1: IPSS-M Adjusted Forest Plot of Top Biological Axes (Both Cohorts)
# ==============================================================================
pick_s_lfs <- s_lfs[s_lfs$feature %in% c("DOM_Mature_Myeloid", "DOM_Stem_minus_Myeloid", "DOM_Stem_Progenitor", "TE_LTR_log2", "TE_LINE_log2", "DOM_Immunity_All_PC1", "DOM_Tcell_Exhaustion", "DOM_Aging_Inflam_PC1"), ]
pick_s_lfs$Cohort_Endpoint <- "Shiozawa BMMNC (Non-ov, LFS, n=78)"

pick_s_os <- s_os[s_os$feature %in% c("TE_LTR_log2", "TE_LINE_log2", "DOM_Mature_Myeloid", "DOM_Stem_minus_Myeloid", "DOM_Immunity_All_PC1"), ]
pick_s_os$Cohort_Endpoint <- "Shiozawa BMMNC (Non-ov, OS, n=83)"

pick_g_lfs <- g_lfs[g_lfs$feature %in% c("SIG_EMK_Erythroid_Mega", "SIG_IMP_minus_EMK", "SIG_Immune_Checkpoint_Exhaust", "SIG_IFN_AntigenPres", "SIG_LSC17_fixed", "DOM_Karimi_Aging_PC1"), ]
pick_g_lfs$Cohort_Endpoint <- "Gerstung CD34+ (Pure Non-ov, LFS, n=76)"

pick_g_os <- g_os[g_os$feature %in% c("SIG_IFN_AntigenPres", "SIG_Immune_Checkpoint_Exhaust", "SIG_EMK_Erythroid_Mega", "SIG_IMP_minus_EMK", "SIG_LSC17_fixed", "DOM_Karimi_Aging_PC1"), ]
pick_g_os$Cohort_Endpoint <- "Gerstung CD34+ (Non-ov, OS, n=82)"

f_all <- rbind(
  pick_s_lfs[, c("Cohort_Endpoint", "feature", "adj_HR", "HR_lo95", "HR_hi95", "LRT_p", "dC_oof", "cNRI_2y")],
  pick_s_os[, c("Cohort_Endpoint", "feature", "adj_HR", "HR_lo95", "HR_hi95", "LRT_p", "dC_oof", "cNRI_2y")],
  pick_g_lfs[, c("Cohort_Endpoint", "feature", "adj_HR", "HR_lo95", "HR_hi95", "LRT_p", "dC_oof", "cNRI_2y")],
  pick_g_os[, c("Cohort_Endpoint", "feature", "adj_HR", "HR_lo95", "HR_hi95", "LRT_p", "dC_oof", "cNRI_2y")]
)
f_all$sig_flag <- ifelse(f_all$LRT_p < 0.05, "LRT p < 0.05", ifelse(f_all$LRT_p < 0.10, "0.05 <= p < 0.10", "p >= 0.10"))
f_all$label_p <- sprintf("HR=%.2f (p=%.3f)", f_all$adj_HR, f_all$LRT_p)

p1 <- ggplot(f_all, aes(x = adj_HR, y = reorder(feature, adj_HR), color = sig_flag)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey45") +
  geom_errorbarh(aes(xmin = pmax(HR_lo95, 0.25), xmax = pmin(HR_hi95, 4.5)), height = 0.22, linewidth = 0.7) +
  geom_point(size = 2.8) +
  geom_text(aes(x = pmin(HR_hi95, 4.5) * 1.04, label = label_p), hjust = 0, size = 2.7, show.legend = FALSE) +
  scale_x_log10(limits = c(0.25, 9.0), breaks = c(0.3, 0.5, 1.0, 2.0, 4.0)) +
  scale_color_manual(values = c("LRT p < 0.05" = "#C0392B", "0.05 <= p < 0.10" = "#D68910", "p >= 0.10" = "#5D6D7E")) +
  facet_wrap(~ Cohort_Endpoint, scales = "free_y", ncol = 2) +
  labs(
    title = "IPSS-M-Adjusted Hazard Ratios of Prespecified External Transcriptomic Axes",
    subtitle = "Strictly non-overlapping subsets (excluding patients matching IPSSMstudy 2,957); HR per +1 SD",
    x = "IPSS-M-Adjusted Hazard Ratio (log scale, 95% CI)",
    y = NULL,
    color = "LRT Significance"
  ) +
  theme_bw(base_size = 10) +
  theme(
    legend.position = "bottom",
    strip.background = element_rect(fill = "#EAEDED"),
    strip.text = element_text(face = "bold", size = 9),
    plot.title = element_text(face = "bold", size = 12),
    panel.grid.minor = element_blank()
  )

ggsave(file.path(fig_dir, "fig1_ipssm_adjusted_forest.png"), p1, width = 12.5, height = 7.2, dpi = 220)

# ==============================================================================
# FIGURE 2: Out-of-Fold Delta C-index (20x5 CV + 95% Boot CI) vs Multi-Feature Ridge
# ==============================================================================
dc_df <- rbind(
  data.frame(
    Group = "Shiozawa BMMNC (Non-ov, LFS, n=78)",
    Model = c("IPSSM + TE_LTR_log2 (1-feat)", "IPSSM + TE_LINE_log2 (1-feat)", "IPSSM + Stem_minus_Myeloid (1-feat)",
              "IPSSM + Mature_Myeloid (1-feat)", "IPSSM + 16 Domain Ridge (nested CV)", "IPSSM + 65 TxSig Ridge (nested CV)"),
    dC = c(s_lfs$dC_oof[s_lfs$feature == "TE_LTR_log2"],
           s_lfs$dC_oof[s_lfs$feature == "TE_LINE_log2"],
           s_lfs$dC_oof[s_lfs$feature == "DOM_Stem_minus_Myeloid"],
           s_lfs$dC_oof[s_lfs$feature == "DOM_Mature_Myeloid"],
           ridge_df$dC_oof[1], ridge_df$dC_oof[2]),
    lo = c(s_lfs$dC_oof_ci_lo[s_lfs$feature == "TE_LTR_log2"],
           s_lfs$dC_oof_ci_lo[s_lfs$feature == "TE_LINE_log2"],
           s_lfs$dC_oof_ci_lo[s_lfs$feature == "DOM_Stem_minus_Myeloid"],
           s_lfs$dC_oof_ci_lo[s_lfs$feature == "DOM_Mature_Myeloid"],
           ridge_df$dC_ci_lo[1], ridge_df$dC_ci_lo[2]),
    hi = c(s_lfs$dC_oof_ci_hi[s_lfs$feature == "TE_LTR_log2"],
           s_lfs$dC_oof_ci_hi[s_lfs$feature == "TE_LINE_log2"],
           s_lfs$dC_oof_ci_hi[s_lfs$feature == "DOM_Stem_minus_Myeloid"],
           s_lfs$dC_oof_ci_hi[s_lfs$feature == "DOM_Mature_Myeloid"],
           ridge_df$dC_ci_hi[1], ridge_df$dC_ci_hi[2]),
    cNRI2 = c(s_lfs$cNRI_2y[s_lfs$feature == "TE_LTR_log2"],
              s_lfs$cNRI_2y[s_lfs$feature == "TE_LINE_log2"],
              s_lfs$cNRI_2y[s_lfs$feature == "DOM_Stem_minus_Myeloid"],
              s_lfs$cNRI_2y[s_lfs$feature == "DOM_Mature_Myeloid"],
              ridge_df$cNRI_2y[1], ridge_df$cNRI_2y[2]),
    Type = c(rep("Single Low-Dim Biological Axis", 4), rep("Multi-Feature Ridge Cox", 2))
  ),
  data.frame(
    Group = "Shiozawa BMMNC (Non-ov, OS, n=83)",
    Model = c("IPSSM + TE_LTR_log2 (1-feat)", "IPSSM + TE_LINE_log2 (1-feat)", "IPSSM + IED172 (1-feat)",
              "IPSSM + Mature_Myeloid (1-feat)", "IPSSM + 16 Domain Ridge (nested CV)"),
    dC = c(s_os$dC_oof[s_os$feature == "TE_LTR_log2"],
           s_os$dC_oof[s_os$feature == "TE_LINE_log2"],
           s_os$dC_oof[s_os$feature == "DOM_IED172"],
           s_os$dC_oof[s_os$feature == "DOM_Mature_Myeloid"],
           ridge_df$dC_oof[4]),
    lo = c(s_os$dC_oof_ci_lo[s_os$feature == "TE_LTR_log2"],
           s_os$dC_oof_ci_lo[s_os$feature == "TE_LINE_log2"],
           s_os$dC_oof_ci_lo[s_os$feature == "DOM_IED172"],
           s_os$dC_oof_ci_lo[s_os$feature == "DOM_Mature_Myeloid"],
           ridge_df$dC_ci_lo[4]),
    hi = c(s_os$dC_oof_ci_hi[s_os$feature == "TE_LTR_log2"],
           s_os$dC_oof_ci_hi[s_os$feature == "TE_LINE_log2"],
           s_os$dC_oof_ci_hi[s_os$feature == "DOM_IED172"],
           s_os$dC_oof_ci_hi[s_os$feature == "DOM_Mature_Myeloid"],
           ridge_df$dC_ci_hi[4]),
    cNRI2 = c(s_os$cNRI_2y[s_os$feature == "TE_LTR_log2"],
              s_os$cNRI_2y[s_os$feature == "TE_LINE_log2"],
              s_os$cNRI_2y[s_os$feature == "DOM_IED172"],
              s_os$cNRI_2y[s_os$feature == "DOM_Mature_Myeloid"],
              ridge_df$cNRI_2y[4]),
    Type = c(rep("Single Low-Dim Biological Axis", 4), "Multi-Feature Ridge Cox")
  ),
  data.frame(
    Group = "Gerstung CD34+ (Pure Non-ov, LFS, n=76)",
    Model = c("IPSSM + EMK_Erythroid_Mega (1-feat)", "IPSSM + Immune_Checkpoint (1-feat)",
              "IPSSM + IMP_minus_EMK (1-feat)", "IPSSM + LSC17_fixed (1-feat)",
              "IPSSM + 13 CD34Sig Ridge (nested CV)"),
    dC = c(g_lfs$dC_oof[g_lfs$feature == "SIG_EMK_Erythroid_Mega"],
           g_lfs$dC_oof[g_lfs$feature == "SIG_Immune_Checkpoint_Exhaust"],
           g_lfs$dC_oof[g_lfs$feature == "SIG_IMP_minus_EMK"],
           g_lfs$dC_oof[g_lfs$feature == "SIG_LSC17_fixed"],
           ridge_df$dC_oof[7]),
    lo = c(g_lfs$dC_oof_ci_lo[g_lfs$feature == "SIG_EMK_Erythroid_Mega"],
           g_lfs$dC_oof_ci_lo[g_lfs$feature == "SIG_Immune_Checkpoint_Exhaust"],
           g_lfs$dC_oof_ci_lo[g_lfs$feature == "SIG_IMP_minus_EMK"],
           g_lfs$dC_oof_ci_lo[g_lfs$feature == "SIG_LSC17_fixed"],
           ridge_df$dC_ci_lo[7]),
    hi = c(g_lfs$dC_oof_ci_hi[g_lfs$feature == "SIG_EMK_Erythroid_Mega"],
           g_lfs$dC_oof_ci_hi[g_lfs$feature == "SIG_Immune_Checkpoint_Exhaust"],
           g_lfs$dC_oof_ci_hi[g_lfs$feature == "SIG_IMP_minus_EMK"],
           g_lfs$dC_oof_ci_hi[g_lfs$feature == "SIG_LSC17_fixed"],
           ridge_df$dC_ci_hi[7]),
    cNRI2 = c(g_lfs$cNRI_2y[g_lfs$feature == "SIG_EMK_Erythroid_Mega"],
              g_lfs$cNRI_2y[g_lfs$feature == "SIG_Immune_Checkpoint_Exhaust"],
              g_lfs$cNRI_2y[g_lfs$feature == "SIG_IMP_minus_EMK"],
              g_lfs$cNRI_2y[g_lfs$feature == "SIG_LSC17_fixed"],
              ridge_df$cNRI_2y[7]),
    Type = c(rep("Single Low-Dim Biological Axis", 4), "Multi-Feature Ridge Cox")
  ),
  data.frame(
    Group = "Gerstung CD34+ (Non-ov, OS, n=82)",
    Model = c("IPSSM + IFN_AntigenPres (1-feat)", "IPSSM + Immune_Checkpoint (1-feat)",
              "IPSSM + EMK_Erythroid_Mega (1-feat)", "IPSSM + LSC17_fixed (1-feat)",
              "IPSSM + 13 CD34Sig Ridge (nested CV)"),
    dC = c(g_os$dC_oof[g_os$feature == "SIG_IFN_AntigenPres"],
           g_os$dC_oof[g_os$feature == "SIG_Immune_Checkpoint_Exhaust"],
           g_os$dC_oof[g_os$feature == "SIG_EMK_Erythroid_Mega"],
           g_os$dC_oof[g_os$feature == "SIG_LSC17_fixed"],
           ridge_df$dC_oof[5]),
    lo = c(g_os$dC_oof_ci_lo[g_os$feature == "SIG_IFN_AntigenPres"],
           g_os$dC_oof_ci_lo[g_os$feature == "SIG_Immune_Checkpoint_Exhaust"],
           g_os$dC_oof_ci_lo[g_os$feature == "SIG_EMK_Erythroid_Mega"],
           g_os$dC_oof_ci_lo[g_os$feature == "SIG_LSC17_fixed"],
           ridge_df$dC_ci_lo[5]),
    hi = c(g_os$dC_oof_ci_hi[g_os$feature == "SIG_IFN_AntigenPres"],
           g_os$dC_oof_ci_hi[g_os$feature == "SIG_Immune_Checkpoint_Exhaust"],
           g_os$dC_oof_ci_hi[g_os$feature == "SIG_EMK_Erythroid_Mega"],
           g_os$dC_oof_ci_hi[g_os$feature == "SIG_LSC17_fixed"],
           ridge_df$dC_ci_hi[5]),
    cNRI2 = c(g_os$cNRI_2y[g_os$feature == "SIG_IFN_AntigenPres"],
              g_os$cNRI_2y[g_os$feature == "SIG_Immune_Checkpoint_Exhaust"],
              g_os$cNRI_2y[g_os$feature == "SIG_EMK_Erythroid_Mega"],
              g_os$cNRI_2y[g_os$feature == "SIG_LSC17_fixed"],
              ridge_df$cNRI_2y[5]),
    Type = c(rep("Single Low-Dim Biological Axis", 4), "Multi-Feature Ridge Cox")
  )
)
dc_df$lbl <- sprintf("%+.3f (2y cNRI=%+.2f)", dc_df$dC, dc_df$cNRI2)

p2 <- ggplot(dc_df, aes(x = dC, y = reorder(Model, dC), color = Type)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.22, linewidth = 0.7) +
  geom_point(size = 2.8) +
  geom_text(aes(x = hi + 0.005, label = lbl), hjust = 0, size = 2.6, show.legend = FALSE) +
  scale_color_manual(values = c("Single Low-Dim Biological Axis" = "#1F618D", "Multi-Feature Ridge Cox" = "#884EA0")) +
  coord_cartesian(xlim = c(-0.12, 0.22)) +
  facet_wrap(~ Group, scales = "free_y", ncol = 2) +
  labs(
    title = "Strictly Out-of-Fold Incremental Delta C-index Above Official IPSS-M (with 95% Bootstrap CI)",
    subtitle = "Repeated stratified 5-fold CV; note wide CIs crossing 0 reflect low event counts (16-29 events) in public cohorts",
    x = "Out-of-Fold Delta C-index (New Model minus Baseline IPSS-M)",
    y = NULL,
    color = "Modeling Strategy"
  ) +
  theme_bw(base_size = 10) +
  theme(
    legend.position = "bottom",
    strip.background = element_rect(fill = "#EAEDED"),
    strip.text = element_text(face = "bold", size = 9),
    plot.title = element_text(face = "bold", size = 11.5),
    panel.grid.minor = element_blank()
  )

ggsave(file.path(fig_dir, "fig2_oof_delta_cindex_and_cnri.png"), p2, width = 13.0, height = 7.0, dpi = 220)

# ==============================================================================
# FIGURE 3: Lower-Risk IPSS-M Subgroup Re-stratification Kaplan-Meier Curves
# ==============================================================================
lr_cats <- c("Very Low", "Low", "Moderate Low")

make_km_df <- function(sf, strata_labels) {
  out <- list()
  idx_start <- 1
  for (i in seq_along(sf$strata)) {
    n_i <- sf$strata[i]
    sel <- idx_start:(idx_start + n_i - 1)
    idx_start <- idx_start + n_i
    df_i <- data.frame(
      time = c(0, sf$time[sel]),
      surv = c(1, sf$surv[sel]),
      lower = c(1, sf$lower[sel]),
      upper = c(1, sf$upper[sel]),
      group = strata_labels[i],
      stringsAsFactors = FALSE
    )
    out[[i]] <- df_i
  }
  do.call(rbind, out)
}

# Panel A: Shiozawa Non-overlap LR-IPSS-M (n=56, LFS) split by TE_LTR_log2 top tertile vs lower 2/3 (or median)
shio_lr <- shio[shio$is_ipssm_overlap == 0 & shio$IPSSMcat_mean %in% lr_cats & is.finite(shio$LFS_YEARS) & shio$LFS_YEARS > 0, ]
q_te <- quantile(shio_lr$TE_LTR_log2, 2/3, na.rm = TRUE)
shio_lr$TE_grp <- factor(ifelse(shio_lr$TE_LTR_log2 >= q_te, "High TE_LTR (Top 1/3)", "Low/Mid TE_LTR (Bottom 2/3)"),
                         levels = c("Low/Mid TE_LTR (Bottom 2/3)", "High TE_LTR (Top 1/3)"))
sf_s <- survfit(Surv(LFS_YEARS, LFS_STATUS) ~ TE_grp, data = shio_lr)
lr_s <- survdiff(Surv(LFS_YEARS, LFS_STATUS) ~ TE_grp, data = shio_lr)
p_s <- 1 - pchisq(lr_s$chisq, df = 1)
km_s <- make_km_df(sf_s, levels(shio_lr$TE_grp))
km_s$Panel <- sprintf("A. Shiozawa LR-IPSS-M (Non-ov, n=%d, %d events)\nTE_LTR Top-Tertile Split (Log-rank p=%.4f; Cont. adj-IPSSM p=0.023)",
                      nrow(shio_lr), sum(shio_lr$LFS_STATUS == 1), p_s)

# Panel B: Gerstung Non-overlap LR-IPSS-M (n=46, OS) split by SIG_EMK_Erythroid_Mega median
gerst_lr <- gerst[gerst$is_ipssm_overlap == 0 & gerst$IPSSMcat_mean %in% lr_cats & is.finite(gerst$OS_YEARS) & gerst$OS_YEARS > 0, ]
med_emk <- median(gerst_lr$SIG_EMK_Erythroid_Mega, na.rm = TRUE)
gerst_lr$EMK_grp <- factor(ifelse(gerst_lr$SIG_EMK_Erythroid_Mega < med_emk, "Low EMK (Immature-skewed)", "High EMK (Erythroid-preserved)"),
                           levels = c("High EMK (Erythroid-preserved)", "Low EMK (Immature-skewed)"))
sf_g <- survfit(Surv(OS_YEARS, OS_STATUS) ~ EMK_grp, data = gerst_lr)
lr_g <- survdiff(Surv(OS_YEARS, OS_STATUS) ~ EMK_grp, data = gerst_lr)
p_g <- 1 - pchisq(lr_g$chisq, df = 1)
km_g <- make_km_df(sf_g, levels(gerst_lr$EMK_grp))
km_g$Panel <- sprintf("B. Gerstung CD34+ LR-IPSS-M (Non-ov, n=%d, %d deaths)\nEMK Differentiation Median Split (Log-rank p=%.4f)",
                      nrow(gerst_lr), sum(gerst_lr$OS_STATUS == 1), p_g)

# Harmonize color factor for favorable vs adverse
km_s$Risk <- ifelse(grepl("High TE", km_s$group), "Transcriptome High-Risk (Occult)", "Transcriptome Low-Risk")
km_g$Risk <- ifelse(grepl("Low EMK", km_g$group), "Transcriptome High-Risk (Occult)", "Transcriptome Low-Risk")
km_both <- rbind(km_s, km_g)

p3 <- ggplot(km_both, aes(x = time, y = surv, color = Risk, fill = Risk)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.14, color = NA) +
  geom_step(linewidth = 1.05) +
  scale_color_manual(values = c("Transcriptome Low-Risk" = "#1F618D", "Transcriptome High-Risk (Occult)" = "#C0392B")) +
  scale_fill_manual(values = c("Transcriptome Low-Risk" = "#1F618D", "Transcriptome High-Risk (Occult)" = "#C0392B")) +
  coord_cartesian(ylim = c(0, 1.02), xlim = c(0, 8)) +
  facet_wrap(~ Panel, scales = "free_x", ncol = 2) +
  labs(
    title = "Re-stratifying 'Occult High-Risk' Patients Inside Lower-Risk IPSS-M (Very Low / Low / Mod-Low)",
    subtitle = "Strictly non-overlapping subsets; exploratory cutpoints shown with 95% Greenwood confidence bands",
    x = "Follow-up Time (Years)",
    y = "Survival Probability (LFS in Panel A / OS in Panel B)",
    color = NULL, fill = NULL
  ) +
  theme_bw(base_size = 10) +
  theme(
    legend.position = "bottom",
    strip.background = element_rect(fill = "#EAEDED"),
    strip.text = element_text(face = "bold", size = 9),
    plot.title = element_text(face = "bold", size = 11.5),
    panel.grid.minor = element_blank()
  )

ggsave(file.path(fig_dir, "fig3_lower_risk_ipssm_km_spotlight.png"), p3, width = 12.2, height = 5.4, dpi = 220)
cat(sprintf("Saved 3 figures! Panel A LR p=%.4f | Panel B LR p=%.4f\n", p_s, p_g))
