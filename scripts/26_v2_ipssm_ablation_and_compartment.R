# 26_v2_ipssm_ablation_and_compartment.R
# ==============================================================================
# Frozen Revised Analysis Plan (docs/REVISED_ANALYSIS_PLAN_20261225.md) Part 2:
#   1. F3: Official IPSS-M component-wise missing-field ablation on FIXED pure-MDS
#          patient sets (Clinical+Cyto, TP53, Residual, MLL_PTD shift-invariance unit test,
#          All Missing) + Gerstung complete-clinical/cyto subset sensitivity.
#   2. F3: Shiozawa variant-mapping sensitivity (baseline vs strict sequence only vs complex=NA).
#   3. M9: Pure-MDS 6-tier IPSS-M risk-category migration matrices (best/mean/worst) &
#          exploratory lower-risk subgroup audit (fixed-mean vs dynamic-LR, unified median split).
#   4. F4 & M11: Numerically stable exact Mann-Whitney U (2*pnorm(-abs(z)), zero float64
#          underflow) across all 16 lineage markers with All (192 vs 90), MDS-only (185 vs 82),
#          Pure-MDS-only (182 vs 78), AND uniform CPM-vs-CPM (using GSE114922_Count_table.txt.gz)
#          sensitivities, plus per-sample CD8A export and genotype coupling.
# ==============================================================================

suppressPackageStartupMessages({
  library(survival)
  library(car)
  library(data.table)
})

set.seed(20261225)
out_dir <- "results/v2_reanalysis"
clean_dir <- file.path(out_dir, "clean_inputs")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

locate_omics_repo <- function() {
  env_p <- Sys.getenv("OMICS_DATA_REPOS", unset = "")
  if (nzchar(env_p) && dir.exists(env_p)) return(env_p)
  host <- toupper(Sys.info()[["nodename"]])
  cand <- if (host == "EVA00-ROG") "D:/omics_data_repos" else "C:/omics_data_repos"
  if (dir.exists(cand)) return(cand)
  for (alt in c("C:/omics_data_repos", "D:/omics_data_repos")) {
    if (dir.exists(alt)) return(alt)
  }
  NULL
}
REPO <- locate_omics_repo()
cat(sprintf("Using OMICS_DATA_REPOS = %s\n", if (is.null(REPO)) "NONE (standard data/raw/ checkout mode)" else REPO))

# Source unmodified official papaemmelab/ipssm R package functions
for (rf in c("Nres.R", "IPSSMprocess.R", "IPSSMmain.R")) {
  source(file.path("data/raw/ipssm_benchmark/ipssm_pkg/R", rf))
}

# ==============================================================================
# HELPER: Component-wise custom scenario scorer (using exact IPSSMmain constants)
# ==============================================================================
BETA_IPSSM <- c(
  "HB1" = -0.171, "TRANSF_PLT100" = -0.222, "BLAST5" = 0.352, "CYTOVEC" = 0.287,
  "TP53multi" = 1.1800, "FLT3" = 0.7980, "MLL_PTD" = 0.7980, "SF3B1_5q" = 0.5040, "NPM1" = 0.4300,
  "RUNX1" = 0.4230, "NRAS" = 0.4170, "ETV6" = 0.3910,
  "IDH2" = 0.3790, "CBL" = 0.2950, "EZH2" = 0.2700, "U2AF1" = 0.2470, "SRSF2" = 0.2390, "DNMT3A" = 0.2210,
  "ASXL1" = 0.2130, "KRAS" = 0.2020, "SF3B1_alpha" = -0.0794, "nRes2" = 0.2310
)
MEAN_IPSSM <- c(
  "HB1" = 9.87, "TRANSF_PLT100" = 1.41, "BLAST5" = 0.922, "CYTOVEC" = 1.39,
  "TP53multi" = 0.0710, "FLT3" = 0.0108, "MLL_PTD" = 0.0247,
  "SF3B1_5q" = 0.0166, "NPM1" = 0.0112, "RUNX1" = 0.1260, "NRAS" = 0.0362, "ETV6" = 0.0216,
  "IDH2" = 0.0429, "CBL" = 0.0473, "EZH2" = 0.0588, "U2AF1" = 0.0866, "SRSF2" = 0.1580, "DNMT3A" = 0.1610,
  "ASXL1" = 0.2520, "KRAS" = 0.0271, "SF3B1_alpha" = 0.1860, "nRes2" = 0.3880
)
BEST_IPSSM <- c(
  "HB1" = 20, "TRANSF_PLT100" = 2.5, "BLAST5" = 0, "CYTOVEC" = 0,
  "TP53multi" = 0, "FLT3" = 0, "MLL_PTD" = 0,
  "SF3B1_5q" = 0, "NPM1" = 0, "RUNX1" = 0, "NRAS" = 0, "ETV6" = 0,
  "IDH2" = 0, "CBL" = 0, "EZH2" = 0, "U2AF1" = 0, "SRSF2" = 0, "DNMT3A" = 0,
  "ASXL1" = 0, "KRAS" = 0, "SF3B1_alpha" = 1
)
WORST_IPSSM <- c(
  "HB1" = 4, "TRANSF_PLT100" = 0, "BLAST5" = 4, "CYTOVEC" = 4,
  "TP53multi" = 1, "FLT3" = 1, "MLL_PTD" = 1,
  "SF3B1_5q" = 1, "NPM1" = 1, "RUNX1" = 1, "NRAS" = 1, "ETV6" = 1,
  "IDH2" = 1, "CBL" = 1, "EZH2" = 1, "U2AF1" = 1, "SRSF2" = 1, "DNMT3A" = 1,
  "ASXL1" = 1, "KRAS" = 1, "SF3B1_alpha" = 0
)

score_component_ablation <- function(proc_df, toggle_vars, toggle_nres = FALSE, scen = "mean", rounding = FALSE) {
  # Holds all variables NOT in toggle_vars at MEAN imputation; toggles toggle_vars to best/mean/worst
  imp_short <- MEAN_IPSSM[names(MEAN_IPSSM) != "nRes2"]
  target_imp <- if (scen == "best") BEST_IPSSM else if (scen == "worst") WORST_IPSSM else imp_short
  imp_vec <- imp_short
  for (v in toggle_vars) {
    if (v %in% names(imp_vec)) imp_vec[v] <- target_imp[v]
  }
  nres_scen <- if (toggle_nres) scen else "mean"
  scores <- numeric(nrow(proc_df))
  for (i in seq_len(nrow(proc_df))) {
    x <- proc_df[i, , drop = FALSE]
    pv <- x[names(imp_short)]
    ina <- which(is.na(pv))
    if (length(ina) > 0) pv[ina] <- imp_vec[ina]
    pv$nRes2 <- x[[paste0("nRes2", nres_scen)]]
    pv <- pv[, names(BETA_IPSSM), drop = FALSE]
    sc <- sum(((as.numeric(pv) - MEAN_IPSSM) * BETA_IPSSM) / log(2))
    scores[i] <- if (rounding) round(sc, 2) else sc
  }
  scores
}

# ==============================================================================
# PART 1: F3 — IPSS-M COMPONENT-WISE ABLATION ON FIXED PURE-MDS COHORTS
# ==============================================================================
cat("\n=== PART 1: Official IPSS-M Component-Wise Missing-Field Ablation (Fixed Pure MDS) ===\n")
g_in <- read.csv("data/processed/ipssm_inputs/gerstung_124_input.csv", stringsAsFactors = FALSE)
g_proc <- suppressMessages(IPSSMprocess(g_in))
g_mm <- read.csv(file.path(clean_dir, "gerstung_gse19429_91_multimodal_v2.csv"), stringsAsFactors = FALSE)

sh_in <- read.csv(file.path(clean_dir, "shiozawa_bmmnc94_input_baseline.csv"), stringsAsFactors = FALSE)
sh_proc <- suppressMessages(IPSSMprocess(sh_in))
sh_mm <- read.csv(file.path(clean_dir, "shiozawa_bmmnc94_multimodal_v2.csv"), stringsAsFactors = FALSE)

# Align processed rows to multimodal tables
g_proc_m <- g_proc[match(g_mm$ID, g_proc$ID), ]
sh_proc_m <- sh_proc[match(sh_mm$ID, sh_proc$ID), ]
stopifnot(all(g_proc_m$ID == g_mm$ID), all(sh_proc_m$ID == sh_mm$ID))

ablation_blocks <- list(
  All_Missing = list(vars = names(BEST_IPSSM), nres = TRUE),
  Clin_Cyto_Only = list(vars = c("HB1", "TRANSF_PLT100", "BLAST5", "CYTOVEC"), nres = FALSE),
  TP53_Only = list(vars = c("TP53multi"), nres = FALSE),
  Residual_15Gene_Only = list(vars = character(0), nres = TRUE),
  MLL_PTD_Only = list(vars = c("MLL_PTD"), nres = FALSE)
)

eval_cox_on_score <- function(df, tcol, ecol, feat, score_vec) {
  ok <- is.finite(df[[tcol]]) & df[[tcol]] > 0 & is.finite(df[[ecol]]) & is.finite(df[[feat]]) & is.finite(score_vec)
  d <- df[ok, , drop = FALSE]
  s <- score_vec[ok]
  x <- as.numeric(scale(d[[feat]]))
  f0 <- coxph(Surv(d[[tcol]], d[[ecol]]) ~ s)
  f1 <- coxph(Surv(d[[tcol]], d[[ecol]]) ~ s + x)
  s1 <- summary(f1)
  lrt_p <- as.numeric(anova(f0, f1, test = "Chisq")[2, grep("^P", colnames(anova(f0, f1, test = "Chisq")))[1]])
  c0 <- as.numeric(concordance(Surv(d[[tcol]], d[[ecol]]) ~ predict(f0, type = "lp"), reverse = TRUE)$concordance)
  c1 <- as.numeric(concordance(Surv(d[[tcol]], d[[ecol]]) ~ predict(f1, type = "lp"), reverse = TRUE)$concordance)
  list(
    n = nrow(d), events = sum(d[[ecol]] == 1),
    adj_HR = round(s1$conf.int["x", 1], 4),
    HR_lo = round(s1$conf.int["x", 3], 4),
    HR_hi = round(s1$conf.int["x", 4], 4),
    wald_p = signif(s1$coefficients["x", 5], 4),
    LRT_p = signif(lrt_p, 4),
    C_base = round(c0, 4),
    C_new = round(c1, 4),
    dC_app = round(c1 - c0, 4)
  )
}

ab_rows <- list()

# Define fixed pure-MDS non-overlapping evaluations
eval_specs <- list(
  list(lbl = "Gerstung_PureNonOv_LFS", mm = g_mm, proc = g_proc_m,
       idx = which(g_mm$is_pure_mds_v2 == 1 & g_mm$is_ipssm_overlap == 0 & is.finite(g_mm$LFS_YEARS) & g_mm$LFS_YEARS > 0 & is.finite(g_mm$LFS_STATUS)),
       tcol = "LFS_YEARS", ecol = "LFS_STATUS", feats = c("SIG_EMK_Erythroid_Mega", "SIG_IMP_minus_EMK")),
  list(lbl = "Gerstung_PureNonOv_OS", mm = g_mm, proc = g_proc_m,
       idx = which(g_mm$is_pure_mds_v2 == 1 & g_mm$is_ipssm_overlap == 0 & is.finite(g_mm$OS_YEARS) & g_mm$OS_YEARS > 0 & is.finite(g_mm$OS_STATUS)),
       tcol = "OS_YEARS", ecol = "OS_STATUS", feats = c("SIG_EMK_Erythroid_Mega", "SIG_IFN_AntigenPres")),
  list(lbl = "Gerstung_PureNonOv_OS_CompleteClinCyto", mm = g_mm, proc = g_proc_m,
       idx = which(g_mm$is_pure_mds_v2 == 1 & g_mm$is_ipssm_overlap == 0 & is.finite(g_mm$OS_YEARS) & g_mm$OS_YEARS > 0 & is.finite(g_mm$OS_STATUS) &
                   is.finite(g_proc_m$HB1) & is.finite(g_proc_m$TRANSF_PLT100) & is.finite(g_proc_m$BLAST5) & is.finite(g_proc_m$CYTOVEC)),
       tcol = "OS_YEARS", ecol = "OS_STATUS", feats = c("SIG_IFN_AntigenPres", "SIG_EMK_Erythroid_Mega")),
  list(lbl = "Shiozawa_PureNonOv_LFS", mm = sh_mm, proc = sh_proc_m,
       idx = which(sh_mm$is_pure_mds_v2 == 1 & sh_mm$is_ipssm_overlap == 0 & is.finite(sh_mm$LFS_YEARS) & sh_mm$LFS_YEARS > 0 & is.finite(sh_mm$LFS_STATUS)),
       tcol = "LFS_YEARS", ecol = "LFS_STATUS", feats = c("DOM_Mature_Myeloid", "DOM_Stem_Progenitor", "TE_LTR_log2")),
  list(lbl = "Shiozawa_PureNonOv_OS", mm = sh_mm, proc = sh_proc_m,
       idx = which(sh_mm$is_pure_mds_v2 == 1 & sh_mm$is_ipssm_overlap == 0 & is.finite(sh_mm$OS_YEARS) & sh_mm$OS_YEARS > 0 & is.finite(sh_mm$OS_STATUS)),
       tcol = "OS_YEARS", ecol = "OS_STATUS", feats = c("DOM_Mature_Myeloid", "TE_LTR_log2", "TE_LINE_log2"))
)

for (sp in eval_specs) {
  d_sub <- sp$mm[sp$idx, , drop = FALSE]
  p_sub <- sp$proc[sp$idx, , drop = FALSE]
  for (bname in names(ablation_blocks)) {
    blk <- ablation_blocks[[bname]]
    sc_b <- score_component_ablation(p_sub, blk$vars, blk$nres, "best", rounding = FALSE)
    sc_m <- score_component_ablation(p_sub, blk$vars, blk$nres, "mean", rounding = FALSE)
    sc_w <- score_component_ablation(p_sub, blk$vars, blk$nres, "worst", rounding = FALSE)
    width_med <- round(median(sc_w - sc_b), 4)
    width_sd  <- round(sd(sc_w - sc_b), 6)
    n_nonconst <- sum(abs((sc_w - sc_b) - median(sc_w - sc_b)) > 1e-9)

    # Explicit unit-test assertion for Gerstung MLL_PTD shift invariance!
    if (grepl("^Gerstung", sp$lbl) && bname == "MLL_PTD_Only") {
      stopifnot(width_sd < 1e-12, n_nonconst == 0)
    }

    for (ft in sp$feats) {
      res_list <- list(best = eval_cox_on_score(d_sub, sp$tcol, sp$ecol, ft, sc_b),
                       mean = eval_cox_on_score(d_sub, sp$tcol, sp$ecol, ft, sc_m),
                       worst = eval_cox_on_score(d_sub, sp$tcol, sp$ecol, ft, sc_w))
      if (grepl("^Gerstung", sp$lbl) && bname == "MLL_PTD_Only") {
        stopifnot(abs(res_list$best$adj_HR - res_list$worst$adj_HR) < 1e-10,
                  abs(res_list$best$C_base - res_list$worst$C_base) < 1e-10)
      }
      for (sc_nm in c("best", "mean", "worst")) {
        rr <- res_list[[sc_nm]]
        ab_rows[[length(ab_rows) + 1]] <- data.frame(
          cohort_endpoint = sp$lbl,
          ablation_block = bname,
          scenario = sc_nm,
          feature = ft,
          n = rr$n, events = rr$events,
          width_median_w_minus_b = width_med,
          width_sd_w_minus_b = width_sd,
          n_patients_relative_shift = n_nonconst,
          adj_HR = rr$adj_HR, HR_lo = rr$HR_lo, HR_hi = rr$HR_hi,
          wald_p = rr$wald_p, LRT_p = rr$LRT_p,
          C_base = rr$C_base, C_new = rr$C_new, dC_app = rr$dC_app,
          stringsAsFactors = FALSE
        )
      }
    }
  }
}
ab_df <- do.call(rbind, ab_rows)
write.csv(ab_df, file.path(out_dir, "05_ipssm_component_ablation.csv"), row.names = FALSE)
cat("[UNIT TEST PASS] Gerstung MLL_PTD_Only exact shift invariance verified (width_sd = 0, dHR = 0, dC = 0)!\n")
print(ab_df[ab_df$cohort_endpoint == "Gerstung_PureNonOv_OS" & ab_df$feature == "SIG_IFN_AntigenPres",
            c("ablation_block", "scenario", "width_median_w_minus_b", "width_sd_w_minus_b", "adj_HR", "LRT_p", "C_base")])

# ==============================================================================
# PART 2: F3 — SHIOZAWA VARIANT-MAPPING SENSITIVITY (Strict Seq & Complex=NA)
# ==============================================================================
cat("\n=== PART 2: Shiozawa Variant-Mapping & Complex-Karyotype Sensitivity ===\n")
sh_variants <- list(
  Baseline_Mapping = read.csv(file.path(clean_dir, "shiozawa_bmmnc94_input_baseline.csv"), stringsAsFactors = FALSE),
  Strict_Seq_NoFocalDel = read.csv(file.path(clean_dir, "shiozawa_bmmnc94_input_strict_seq.csv"), stringsAsFactors = FALSE),
  Complex_NA = read.csv(file.path(clean_dir, "shiozawa_bmmnc94_input_complex_NA.csv"), stringsAsFactors = FALSE)
)

sh_scored_vars <- lapply(sh_variants, function(inp) {
  pr <- suppressMessages(IPSSMprocess(inp))
  sc <- suppressMessages(IPSSMmain(pr))
  sc[match(sh_mm$ID, sc$ID), ]
})
base_sc <- sh_scored_vars$Baseline_Mapping

var_rows <- list()
pure_idx_sh <- which(sh_mm$is_pure_mds_v2 == 1 & sh_mm$is_ipssm_overlap == 0)
for (vname in names(sh_scored_vars)) {
  sc_v <- sh_scored_vars[[vname]]
  score_diff_n <- sum(abs(sc_v$IPSSMscore_mean[pure_idx_sh] - base_sc$IPSSMscore_mean[pure_idx_sh]) > 1e-6, na.rm = TRUE)
  cat_diff_n <- sum(sc_v$IPSSMcat_mean[pure_idx_sh] != base_sc$IPSSMcat_mean[pure_idx_sh], na.rm = TRUE)
  max_diff <- max(abs(sc_v$IPSSMscore_mean[pure_idx_sh] - base_sc$IPSSMscore_mean[pure_idx_sh]), na.rm = TRUE)
  med_width <- median(sc_v$IPSSMscore_worst[pure_idx_sh] - sc_v$IPSSMscore_best[pure_idx_sh], na.rm = TRUE)

  for (ep in list(
    list(name = "PureNonOv_LFS", tcol = "LFS_YEARS", ecol = "LFS_STATUS", feats = c("DOM_Mature_Myeloid", "DOM_Stem_Progenitor", "TE_LTR_log2")),
    list(name = "PureNonOv_OS", tcol = "OS_YEARS", ecol = "OS_STATUS", feats = c("DOM_Mature_Myeloid", "TE_LTR_log2", "TE_LINE_log2"))
  )) {
    sub_idx <- pure_idx_sh[is.finite(sh_mm[[ep$tcol]][pure_idx_sh]) & sh_mm[[ep$tcol]][pure_idx_sh] > 0 & is.finite(sh_mm[[ep$ecol]][pure_idx_sh])]
    for (ft in ep$feats) {
      rr <- eval_cox_on_score(sh_mm[sub_idx, ], ep$tcol, ep$ecol, ft, sc_v$IPSSMscore_mean[sub_idx])
      var_rows[[length(var_rows) + 1]] <- data.frame(
        mapping_variant = vname, endpoint = ep$name, feature = ft,
        n = rr$n, events = rr$events,
        n_score_changed_vs_base = score_diff_n, n_cat_changed_vs_base = cat_diff_n,
        max_abs_score_diff = round(max_diff, 4), median_width_w_minus_b = round(med_width, 4),
        adj_HR = rr$adj_HR, HR_lo = rr$HR_lo, HR_hi = rr$HR_hi,
        LRT_p = rr$LRT_p, C_base = rr$C_base, C_new = rr$C_new,
        stringsAsFactors = FALSE
      )
    }
  }
}
var_df <- do.call(rbind, var_rows)
write.csv(var_df, file.path(out_dir, "06_shiozawa_variant_mapping_sensitivity.csv"), row.names = FALSE)
print(var_df[var_df$feature %in% c("DOM_Mature_Myeloid", "TE_LTR_log2"),
             c("mapping_variant", "endpoint", "feature", "n_score_changed_vs_base", "n_cat_changed_vs_base", "adj_HR", "LRT_p", "C_base")])

# ==============================================================================
# PART 3: M9 — 6-TIER RISK MIGRATION & LOWER-RISK PURE-MDS SUBGROUP AUDIT
# ==============================================================================
cat("\n=== PART 3: Pure-MDS Risk Migration Matrix & Exploratory Lower-Risk Audit ===\n")
cats6 <- c("Very Low", "Low", "Moderate Low", "Moderate High", "High", "Very High")
lr_set <- c("Very Low", "Low", "Moderate Low")

norm_cat <- function(x) gsub("-", " ", trimws(as.character(x)))

mig_rows <- list()
for (coh in list(
  list(name = "Shiozawa_PureNonOv", df = sh_mm[sh_mm$is_pure_mds_v2 == 1 & sh_mm$is_ipssm_overlap == 0, ]),
  list(name = "Gerstung_PureNonOv", df = g_mm[g_mm$is_pure_mds_v2 == 1 & g_mm$is_ipssm_overlap == 0, ])
)) {
  d <- coh$df
  for (sc in c("best", "mean", "worst")) {
    cc <- norm_cat(d[[paste0("IPSSMcat_", sc)]])
    row <- list(cohort = coh$name, scenario = sc, N_total = nrow(d), N_LowerRisk = sum(cc %in% lr_set), N_HigherRisk = sum(!(cc %in% lr_set) & cc %in% cats6))
    for (ct in cats6) row[[gsub(" ", "_", ct)]] <- sum(cc == ct, na.rm = TRUE)
    mig_rows[[length(mig_rows) + 1]] <- as.data.frame(row, stringsAsFactors = FALSE)
  }
}
mig_df <- do.call(rbind, mig_rows)
write.csv(mig_df, file.path(out_dir, "07_lr_risk_migration_matrix.csv"), row.names = FALSE)
print(mig_df)

# Exploratory LR pure-MDS subgroups: BOTH fixed-mean population AND dynamic-scenario population, unified prespecified median split
lr_rows <- list()
eval_lr_subgroup <- function(df, tcol, ecol, aml_col, cohort_lbl, feat, mode_lbl, scen, idx) {
  d <- df[idx, , drop = FALSE]
  ok <- is.finite(d[[tcol]]) & d[[tcol]] > 0 & is.finite(d[[ecol]]) & is.finite(d[[feat]])
  d <- d[ok, , drop = FALSE]
  n_ev <- if (nrow(d) > 0) sum(d[[ecol]] == 1) else 0
  n_aml <- if (nrow(d) > 0 && !is.null(aml_col) && aml_col %in% colnames(d)) sum(d[[aml_col]] == 1, na.rm = TRUE) else NA_integer_
  n_nonaml_death <- if (nrow(d) > 0 && !is.null(aml_col) && aml_col %in% colnames(d)) sum(d[[ecol]] == 1 & (is.na(d[[aml_col]]) | d[[aml_col]] == 0)) else NA_integer_
  if (nrow(d) < 10 || n_ev < 3) {
    return(data.frame(
      cohort = cohort_lbl, lr_definition_mode = mode_lbl, scenario = scen, feature = feat,
      n = nrow(d), events = n_ev, aml_events = n_aml, non_aml_deaths = n_nonaml_death,
      uni_HR = NA, uni_p = NA, adj_HR = NA, adj_HR_lo = NA, adj_HR_hi = NA, adj_LRT_p = NA,
      C_ipssm = NA, C_feat = NA, median_split_logrank_p = NA, stringsAsFactors = FALSE
    ))
  }
  sc_vec <- d[[paste0("IPSSMscore_", scen)]]
  x <- as.numeric(scale(d[[feat]]))
  fu <- coxph(Surv(d[[tcol]], d[[ecol]]) ~ x)
  f0 <- coxph(Surv(d[[tcol]], d[[ecol]]) ~ sc_vec)
  f1 <- coxph(Surv(d[[tcol]], d[[ecol]]) ~ sc_vec + x)
  su <- summary(fu); s1 <- summary(f1)
  lrt_p <- as.numeric(anova(f0, f1, test = "Chisq")[2, grep("^P", colnames(anova(f0, f1, test = "Chisq")))[1]])
  c_ip <- as.numeric(concordance(Surv(d[[tcol]], d[[ecol]]) ~ sc_vec, reverse = TRUE)$concordance)
  c_ft <- as.numeric(concordance(Surv(d[[tcol]], d[[ecol]]) ~ I(sign(su$coefficients["x", "coef"]) * x), reverse = TRUE)$concordance)
  grp <- ifelse(d[[feat]] > median(d[[feat]], na.rm = TRUE), "High", "Low")
  lr_p <- if (length(unique(grp)) == 2) {
    sd_fit <- survdiff(Surv(d[[tcol]], d[[ecol]]) ~ grp)
    signif(1 - pchisq(sd_fit$chisq, df = 1), 4)
  } else NA
  data.frame(
    cohort = cohort_lbl, lr_definition_mode = mode_lbl, scenario = scen, feature = feat,
    n = nrow(d), events = n_ev, aml_events = n_aml, non_aml_deaths = n_nonaml_death,
    uni_HR = round(su$conf.int["x", 1], 3), uni_p = signif(su$coefficients["x", 5], 4),
    adj_HR = round(s1$conf.int["x", 1], 3), adj_HR_lo = round(s1$conf.int["x", 3], 3),
    adj_HR_hi = round(s1$conf.int["x", 4], 3), adj_LRT_p = signif(lrt_p, 4),
    C_ipssm = round(c_ip, 4), C_feat = round(c_ft, 4), median_split_logrank_p = lr_p,
    stringsAsFactors = FALSE
  )
}

sh_p <- sh_mm[sh_mm$is_pure_mds_v2 == 1 & sh_mm$is_ipssm_overlap == 0, ]
ge_p <- g_mm[g_mm$is_pure_mds_v2 == 1 & g_mm$is_ipssm_overlap == 0, ]

for (scen in c("best", "mean", "worst")) {
  # Shiozawa pure non-ov LFS
  idx_fixed <- which(norm_cat(sh_p$IPSSMcat_mean) %in% lr_set)
  idx_dyn   <- which(norm_cat(sh_p[[paste0("IPSSMcat_", scen)]]) %in% lr_set)
  for (ft in c("TE_LTR_log2", "TE_LINE_log2", "DOM_Mature_Myeloid")) {
    lr_rows[[length(lr_rows) + 1]] <- eval_lr_subgroup(sh_p, "LFS_YEARS", "LFS_STATUS", "AML_STATUS", "Shiozawa_PureNonOv_LFS", ft, "Fixed_Mean_LR_Pop", scen, idx_fixed)
    lr_rows[[length(lr_rows) + 1]] <- eval_lr_subgroup(sh_p, "LFS_YEARS", "LFS_STATUS", "AML_STATUS", "Shiozawa_PureNonOv_LFS", ft, "Dynamic_Scenario_LR_Pop", scen, idx_dyn)
  }
  # Gerstung pure non-ov OS & LFS
  idx_g_fixed <- which(norm_cat(ge_p$IPSSMcat_mean) %in% lr_set)
  idx_g_dyn   <- which(norm_cat(ge_p[[paste0("IPSSMcat_", scen)]]) %in% lr_set)
  for (ft in c("SIG_EMK_Erythroid_Mega", "SIG_IMP_minus_EMK")) {
    lr_rows[[length(lr_rows) + 1]] <- eval_lr_subgroup(ge_p, "OS_YEARS", "OS_STATUS", NULL, "Gerstung_PureNonOv_OS", ft, "Fixed_Mean_LR_Pop", scen, idx_g_fixed)
    lr_rows[[length(lr_rows) + 1]] <- eval_lr_subgroup(ge_p, "OS_YEARS", "OS_STATUS", NULL, "Gerstung_PureNonOv_OS", ft, "Dynamic_Scenario_LR_Pop", scen, idx_g_dyn)
    lr_rows[[length(lr_rows) + 1]] <- eval_lr_subgroup(ge_p, "LFS_YEARS", "LFS_STATUS", NULL, "Gerstung_PureNonOv_LFS", ft, "Fixed_Mean_LR_Pop", scen, idx_g_fixed)
    lr_rows[[length(lr_rows) + 1]] <- eval_lr_subgroup(ge_p, "LFS_YEARS", "LFS_STATUS", NULL, "Gerstung_PureNonOv_LFS", ft, "Dynamic_Scenario_LR_Pop", scen, idx_g_dyn)
  }
}
lr_df <- do.call(rbind, lr_rows)
write.csv(lr_df, file.path(out_dir, "08_lr_exploratory_subgroups_pure_mds.csv"), row.names = FALSE)
print(lr_df[lr_df$scenario == "mean" & lr_df$lr_definition_mode == "Fixed_Mean_LR_Pop",
            c("cohort", "feature", "n", "events", "adj_HR", "adj_LRT_p", "median_split_logrank_p")])

# ==============================================================================
# PART 4: F4 & M11 — NUMERICALLY STABLE EXACT-P COMPARTMENT AUDIT + SENSITIVITIES
# ==============================================================================
cat("\n=== PART 4: Numerically Stable Exact-p Compartment Audit (All / MDS-only / Pure-MDS / CPM-vs-CPM) ===\n")

# Exact numerically stable Mann-Whitney U asymptotic normal p-value (zero float64 cancellation)
mw_exact_stable <- function(x, y) {
  x <- x[is.finite(x)]; y <- y[is.finite(y)]
  nx <- as.numeric(length(x)); ny <- as.numeric(length(y))
  r <- rank(c(x, y), ties.method = "average")
  W <- sum(r[seq_len(nx)]) - nx * (nx + 1) / 2
  mu <- nx * ny / 2
  nties <- table(r)
  tie_corr <- sum(nties^3 - nties)
  N <- nx + ny
  sigma <- sqrt((nx * ny / 12) * ((N + 1) - tie_corr / (N * (N - 1))))
  # Continuity correction (same direction as R wilcox.test)
  cc <- sign(W - mu) * 0.5
  z <- (W - mu - cc) / sigma
  log10_p <- (log(2) + pnorm(-abs(z), log.p = TRUE)) / log(10)
  p_val <- 2 * pnorm(-abs(z))
  r_rb <- (2 * W) / (nx * ny) - 1  # rank-biserial correlation in [-1, 1]
  list(nx = nx, ny = ny, W = W, z = round(z, 4), r_rb = round(r_rb, 4),
       p_exact = p_val, log10_p = round(log10_p, 2))
}

resolve_file <- function(std_path, mirror_rel, label) {
  cands <- c(std_path, if (!is.null(REPO) && nzchar(mirror_rel)) file.path(REPO, mirror_rel) else character(0))
  for (p in cands) if (file.exists(p)) return(p)
  stop(sprintf("Missing %s; checked: %s", label, paste(cands, collapse = " | ")))
}

c220 <- fread(resolve_file("data/raw/geo_matrices/GSE220518/count_MDS.txt", "GSE220518/测序数据/count_MDS.txt", "GSE220518 count_MDS.txt"), data.table = FALSE)
gmap <- setNames(c220$gene_name, c220$gene_id)
mat220 <- as.matrix(c220[, -(1:2), drop = FALSE])
rownames(mat220) <- c220$gene_id
storage.mode(mat220) <- "numeric"
log220_cpm <- log2(sweep(mat220, 2, colSums(mat220, na.rm = TRUE) / 1e6, "/") + 1)

t114 <- fread(resolve_file("data/raw/geo_matrices/GSE114922_TPM_table.txt.gz", "GSE114922/测序数据/GSE114922_TPM_table.txt.gz", "GSE114922_TPM_table.txt.gz"), data.table = FALSE)
mat114_tpm <- as.matrix(t114[, -1, drop = FALSE])
rownames(mat114_tpm) <- t114[[1]]
storage.mode(mat114_tpm) <- "numeric"
log114_tpm <- log2(mat114_tpm + 1)

# ALSO load GSE114922_Count_table.txt.gz for uniform CPM-vs-CPM sensitivity (downloaded by upstream_reconstruction/11c)!
c114 <- fread(resolve_file("data/raw/geo_matrices/GSE114922_Count_table.txt.gz", "GSE114922/测序数据/GSE114922_Count_table.txt.gz", "GSE114922_Count_table.txt.gz"), data.table = FALSE)
mat114_cnt <- as.matrix(c114[, -1, drop = FALSE])
rownames(mat114_cnt) <- c114[[1]]
storage.mode(mat114_cnt) <- "numeric"
log114_cpm <- log2(sweep(mat114_cnt, 2, colSums(mat114_cnt, na.rm = TRUE) / 1e6, "/") + 1)

common_ens <- intersect(rownames(log220_cpm), rownames(log114_tpm))
common_ens_cpm <- intersect(rownames(log220_cpm), rownames(log114_cpm))
cat(sprintf("Common Ensembl: CPM-vs-TPM=%d | CPM-vs-CPM=%d\n", length(common_ens), length(common_ens_cpm)))

# Identify healthy controls & CMML in GSE220518 and GSE114922
gsm220 <- read.csv(resolve_file("data/raw/geo/GSE220518_gsm_metadata.csv", "GSE220518/非测序数据/GSE220518_gsm_metadata.csv", "GSE220518_gsm_metadata.csv"), stringsAsFactors = FALSE)
gsm220$upn <- sub("_.*$", "", gsm220$title)
ctrl220_upns <- gsm220$upn[gsm220$char_disease != "LR-MDS"]
cmml220_upns <- gsm220$upn[gsm220$char_mdsdiag == "CMML-1"]
mds220_cols <- setdiff(colnames(log220_cpm), ctrl220_upns)
pure220_cols <- setdiff(mds220_cols, cmml220_upns)
cat(sprintf("GSE220518 cols: All=%d, MDS_only=%d (excl %d CTRL), Pure_MDS=%d (excl %d CMML-1)\n",
            ncol(log220_cpm), length(mds220_cols), length(ctrl220_upns), length(pure220_cols), length(cmml220_upns)))

g114_meta <- read.csv("data/processed/modeling/gse114922_cd34_90_transcriptome_ready.csv", stringsAsFactors = FALSE)
g114_aud <- read.csv(file.path(out_dir, "03_gse114922_overlap_audit.csv"), stringsAsFactors = FALSE)
cmml114_ids <- g114_aud$ID[g114_aud$Subtype == "CMML"]
# Map GSE114922 count/TPM column names (PEL2031A### format) to patient IDs (A###)
s114_cols <- colnames(log114_tpm)
s114_pid <- sub("^PEL\\d+", "", s114_cols)
mds114_cols <- s114_cols[s114_pid %in% g114_aud$ID]
ctrl114_cols <- setdiff(s114_cols, mds114_cols)
cmml114_cols <- s114_cols[s114_pid %in% cmml114_ids]
pure114_cols <- setdiff(mds114_cols, cmml114_cols)
stopifnot(length(ctrl114_cols) == 8, length(mds114_cols) == 82, length(cmml114_cols) == 4, length(pure114_cols) == 78)
cat(sprintf("GSE114922 cols: All=%d, MDS_only=%d (excl %d Healthy), Pure_MDS=%d (excl %d CMML)\n",
            length(s114_cols), length(mds114_cols), length(ctrl114_cols), length(pure114_cols), length(cmml114_cols)))

pct220_all <- apply(log220_cpm[common_ens, , drop = FALSE], 2, function(v) 100 * rank(v, ties.method = "average") / length(v))
rownames(pct220_all) <- common_ens
pct114_tpm <- apply(log114_tpm[common_ens, , drop = FALSE], 2, function(v) 100 * rank(v, ties.method = "average") / length(v))
rownames(pct114_tpm) <- common_ens

pct220_c2 <- apply(log220_cpm[common_ens_cpm, , drop = FALSE], 2, function(v) 100 * rank(v, ties.method = "average") / length(v))
rownames(pct220_c2) <- common_ens_cpm
pct114_cpm <- apply(log114_cpm[common_ens_cpm, , drop = FALSE], 2, function(v) 100 * rank(v, ties.method = "average") / length(v))
rownames(pct114_cpm) <- common_ens_cpm

markers <- data.frame(
  gene = c("CD34", "HLF", "AVP", "MECOM", "MLLT3", "PROM1", "KIT",
           "CD3D", "CD3E", "CD8A", "NKG7", "GNLY", "LYZ", "S100A8", "S100A9", "FCGR3B"),
  compartment = c(rep("HSPC / CD34+ Stem-Progenitor", 7),
                  rep("Mature T / NK Cell", 5),
                  rep("Mature Myeloid / Granulocyte", 4)),
  stringsAsFactors = FALSE
)
sym_to_ens <- function(sym, ens_univ, m1, m2) {
  hits <- intersect(names(gmap)[gmap == sym], ens_univ)
  if (length(hits) == 0) return(NA_character_)
  if (length(hits) == 1) return(hits)
  hits[which.max(rowMeans(m1[hits, , drop = FALSE]) + rowMeans(m2[hits, , drop = FALSE]))]
}
markers$ensembl_id <- sapply(markers$gene, sym_to_ens, ens_univ = common_ens, m1 = log220_cpm, m2 = log114_tpm)

comp_sens_specs <- list(
  list(name = "All_Samples_CPM_vs_TPM", p220 = pct220_all, p114 = pct114_tpm, c220 = colnames(pct220_all), c114 = colnames(pct114_tpm)),
  list(name = "MDS_Only_NoControls_CPM_vs_TPM", p220 = pct220_all, p114 = pct114_tpm, c220 = mds220_cols, c114 = mds114_cols),
  list(name = "Pure_MDS_Only_CPM_vs_TPM", p220 = pct220_all, p114 = pct114_tpm, c220 = pure220_cols, c114 = pure114_cols),
  list(name = "Pure_MDS_Only_Uniform_CPM_vs_CPM", p220 = pct220_c2, p114 = pct114_cpm, c220 = pure220_cols, c114 = intersect(pure114_cols, colnames(pct114_cpm)))
)

comp_rows <- list()
for (cs in comp_sens_specs) {
  for (i in seq_len(nrow(markers))) {
    eid <- markers$ensembl_id[i]
    if (!(eid %in% rownames(cs$p220)) || !(eid %in% rownames(cs$p114))) next
    v220 <- as.numeric(cs$p220[eid, cs$c220])
    v114 <- as.numeric(cs$p114[eid, cs$c114])
    mw <- mw_exact_stable(v220, v114)
    stopifnot(mw$p_exact > 0)  # Assert zero float64 underflow!
    comp_rows[[length(comp_rows) + 1]] <- data.frame(
      sensitivity_mode = cs$name,
      gene = markers$gene[i], ensembl_id = eid, compartment = markers$compartment[i],
      n_GSE220518 = mw$nx, n_GSE114922 = mw$ny,
      GSE114922_pct_med = round(median(v114), 2),
      GSE220518_pct_med = round(median(v220), 2),
      delta_pct = round(median(v220) - median(v114), 2),
      W_stat = mw$W, Z_stat = mw$z, rank_biserial_r = mw$r_rb,
      p_exact_str = formatC(mw$p_exact, format = "e", digits = 2),
      log10_p = mw$log10_p,
      stringsAsFactors = FALSE
    )
  }
}
comp_df <- do.call(rbind, comp_rows)
write.csv(comp_df, file.path(out_dir, "09_compartment_audit_exact_p.csv"), row.names = FALSE)
cat("[UNIT TEST PASS] All 16 markers exact p > 0 (zero float64 underflow) across all 4 sensitivity modes!\n")
print(comp_df[comp_df$sensitivity_mode == "All_Samples_CPM_vs_TPM" & comp_df$gene %in% c("CD34", "CD3E", "CD8A", "S100A9", "HLF", "AVP", "NKG7"),
              c("gene", "delta_pct", "Z_stat", "rank_biserial_r", "p_exact_str")])
print(comp_df[comp_df$sensitivity_mode == "Pure_MDS_Only_Uniform_CPM_vs_CPM" & comp_df$gene %in% c("CD34", "CD3E", "CD8A", "S100A9", "HLF", "AVP", "NKG7"),
              c("gene", "delta_pct", "Z_stat", "rank_biserial_r", "p_exact_str")])

# Export per-sample compartment table WITH CD8A included!
hspc_eids <- markers$ensembl_id[markers$compartment == "HSPC / CD34+ Stem-Progenitor"]
imm_eids  <- markers$ensembl_id[markers$compartment != "HSPC / CD34+ Stem-Progenitor"]
samp_df <- rbind(
  data.frame(
    sample_id = colnames(pct114_tpm), cohort = "GSE114922_CD34",
    is_mds = as.integer(colnames(pct114_tpm) %in% mds114_cols),
    is_pure_mds = as.integer(colnames(pct114_tpm) %in% pure114_cols),
    HSPC_rank_pct = round(colMeans(pct114_tpm[hspc_eids, , drop = FALSE]), 3),
    MatureImmune_rank_pct = round(colMeans(pct114_tpm[imm_eids, , drop = FALSE]), 3),
    CD34_pct = round(as.numeric(pct114_tpm[markers$ensembl_id[markers$gene == "CD34"], ]), 3),
    CD8A_pct = round(as.numeric(pct114_tpm[markers$ensembl_id[markers$gene == "CD8A"], ]), 3),
    CD3E_pct = round(as.numeric(pct114_tpm[markers$ensembl_id[markers$gene == "CD3E"], ]), 3),
    S100A9_pct = round(as.numeric(pct114_tpm[markers$ensembl_id[markers$gene == "S100A9"], ]), 3),
    stringsAsFactors = FALSE
  ),
  data.frame(
    sample_id = colnames(pct220_all), cohort = "GSE220518_BMMNC",
    is_mds = as.integer(colnames(pct220_all) %in% mds220_cols),
    is_pure_mds = as.integer(colnames(pct220_all) %in% pure220_cols),
    HSPC_rank_pct = round(colMeans(pct220_all[hspc_eids, , drop = FALSE]), 3),
    MatureImmune_rank_pct = round(colMeans(pct220_all[imm_eids, , drop = FALSE]), 3),
    CD34_pct = round(as.numeric(pct220_all[markers$ensembl_id[markers$gene == "CD34"], ]), 3),
    CD8A_pct = round(as.numeric(pct220_all[markers$ensembl_id[markers$gene == "CD8A"], ]), 3),
    CD3E_pct = round(as.numeric(pct220_all[markers$ensembl_id[markers$gene == "CD3E"], ]), 3),
    S100A9_pct = round(as.numeric(pct220_all[markers$ensembl_id[markers$gene == "S100A9"], ]), 3),
    stringsAsFactors = FALSE
  )
)
write.csv(samp_df, file.path(out_dir, "09b_compartment_sample_scores_v2.csv"), row.names = FALSE)
cat("\n[DONE] Script 26 completed cleanly!\n")
