# 27_v2_unified_pure_mds_benchmark.R
# ==============================================================================
# Frozen Revised Analysis Plan (docs/REVISED_ANALYSIS_PLAN_20261225.md) Part 3:
#   1. M3: Orthogonal 2x2 Disease-Scope x Deduplication ablation + B=500 event-matched
#          random-drop controls.
#   2. F2, M10, M13, D1 A: Unified pure-MDS single-cohort Cox + cox.zph (best/mean/worst),
#          Shiozawa Fine-Gray (cmprsk::crr) & cause-specific competing risks,
#          exact Firth penalized logistic regression on TRIAGE pure MDS (n=166, 30 MDSp),
#          and SI 4-cell Stouffer sensitivity table (strictly NO cross-lineage pooled HR!).
#   3. M5, M6, M7, M8, M12, M_new2, M_new5, D3 A:
#        - Shared saved 20x5 stratified outer-fold index per pure-MDS cohort
#        - 100% in-fold preprocessing (PCA loadings, multi-component domain scaling, inner Ridge)
#        - Exact same-fold paired single-axis vs nested Ridge (with explicit failure logs)
#        - OOF Evaluation Artifact dissection: TRIAGE fixed/within-fold/pooled + 500-run sim,
#          AND Cox fixed raw IPSS-M / within-fold comparable-pair weighted / pooled OOF C-index
#        - Tiered uncertainty: ID-grouped full-pipeline patient bootstrap (B=200, zero cross-fold
#          patient leakage!) for core single axes; descriptive repeat-CV median/IQR & failure rate
#          for nested Ridge; conditional fixed-OOF paired bootstrap (B=400)
#        - Matched random gene-set null (B=200) on identical saved outer folds
#        - Calibration (CITL, calibration slope 95% CI, IPCW Brier, at-risk) + 11-threshold DCA
#          (integer basis points, shared evaluable threshold lock across base & enhanced models)
#        - Riley et al. validation sample-size illustration + R sessionInfo() snapshot
# ==============================================================================

suppressPackageStartupMessages({
  library(survival)
  library(glmnet)
  library(timeROC)
  library(cmprsk)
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
  for (alt in c("C:/omics_data_repos", "D:/omics_data_repos")) if (dir.exists(alt)) return(alt)
  NULL
}
REPO <- locate_omics_repo()
resolve_upstream <- function(std_p, mir_rel) {
  cands <- c(std_p, if (!is.null(REPO)) file.path(REPO, mir_rel) else character(0))
  for (p in cands) if (file.exists(p)) return(p)
  stop(sprintf("Missing upstream matrix; checked: %s", paste(cands, collapse = " | ")))
}

# Load unified pure-MDS v2 clean tables
sh_mm <- read.csv(file.path(clean_dir, "shiozawa_bmmnc94_multimodal_v2.csv"), stringsAsFactors = FALSE)
ge_mm <- read.csv(file.path(clean_dir, "gerstung_gse19429_91_multimodal_v2.csv"), stringsAsFactors = FALSE)
tr_mm <- read.csv(file.path(clean_dir, "triage_gse220518_169_multimodal_v2.csv"), stringsAsFactors = FALSE)

# Load raw Shiozawa transcriptome scores for STRICT in-fold domain & PCA construction
sh_raw_tx <- read.csv("data/processed/audit_tables/shiozawa_bmmnc94_transcriptome_scores.csv", stringsAsFactors = FALSE, check.names = FALSE)
sh_raw_tx <- sh_raw_tx[match(sh_mm$ID, sh_raw_tx$ID), ]
stopifnot(all(sh_raw_tx$ID == sh_mm$ID))

sh_tx_cols <- setdiff(colnames(sh_raw_tx), "ID")
sh_aging_cols <- grep("^Aging_", sh_tx_cols, value = TRUE)
sh_myeloid_cols <- intersect(c("Cellular_Decomposition_GMP-like", "Cellular_Decomposition_Promono-like",
                               "Cellular_Decomposition_Monocyte-like", "Cellular_Decomposition_Myeloid",
                               "Cellular_Decomposition_Myeloid-like"), sh_tx_cols)
sh_immature_cols <- intersect(c("Cellular_Decomposition_HSC-like", "Cellular_Decomposition_Progenitor-like",
                                "Cellular_Decomposition_HSC/Prog", "Immunology_Stemness"), sh_tx_cols)
sh_tcell_cols <- intersect(c("Immunology_CD8+ T cells", "Immunology_Cytotoxic cells", "Immunology_T cells",
                             "Immunology_Effectors", "Immunology_Central memory", "Immunology_Cytotolytic score",
                             "Immunology_TIS"), sh_tx_cols)
sh_exhaust_cols <- intersect(c("Immunology_Exhausted CD8+ T cells", "Immunology_Exhausted progenitors",
                               "Immunology_Terminal exhausted", "Immunology_Negative ICP (manually curated)",
                               "Immunology_CART dysfunction"), sh_tx_cols)
ge_kss_cols <- grep("^KARIMI_SS_", colnames(ge_mm), value = TRUE)

# Helper: strict in-fold feature transformer (fits center/scale/PCA on train indices, applies to train & test)
transform_shio_axis_infold <- function(axis_name, raw_df, te_df, tr_idx, te_idx) {
  fit_mean_z <- function(cols) {
    M_tr <- as.matrix(raw_df[tr_idx, cols, drop = FALSE])
    M_te <- as.matrix(raw_df[te_idx, cols, drop = FALSE])
    mu <- colMeans(M_tr, na.rm = TRUE); sdv <- apply(M_tr, 2, sd, na.rm = TRUE); sdv[!is.finite(sdv) | sdv == 0] <- 1
    z_tr <- rowMeans(scale(M_tr, center = mu, scale = sdv), na.rm = TRUE)
    z_te <- rowMeans(scale(M_te, center = mu, scale = sdv), na.rm = TRUE)
    m2 <- mean(z_tr, na.rm = TRUE); s2 <- sd(z_tr, na.rm = TRUE); if (!is.finite(s2) || s2 == 0) s2 <- 1
    list(tr = (z_tr - m2) / s2, te = (z_te - m2) / s2)
  }
  if (axis_name == "DOM_Mature_Myeloid") return(fit_mean_z(sh_myeloid_cols))
  if (axis_name == "DOM_Stem_Progenitor") return(fit_mean_z(sh_immature_cols))
  if (axis_name == "DOM_Tcell_Effector_TIS") return(fit_mean_z(sh_tcell_cols))
  if (axis_name == "DOM_Tcell_Exhaustion") return(fit_mean_z(sh_exhaust_cols))
  if (axis_name == "DOM_Stem_minus_Myeloid") {
    a <- fit_mean_z(sh_immature_cols); b <- fit_mean_z(sh_myeloid_cols)
    d_tr <- a$tr - b$tr; d_te <- a$te - b$te
    m2 <- mean(d_tr); s2 <- sd(d_tr); if (!is.finite(s2) || s2 == 0) s2 <- 1
    return(list(tr = (d_tr - m2) / s2, te = (d_te - m2) / s2))
  }
  if (axis_name == "DOM_Aging_Inflam_PC1") {
    M_tr <- as.matrix(raw_df[tr_idx, sh_aging_cols, drop = FALSE])
    M_te <- as.matrix(raw_df[te_idx, sh_aging_cols, drop = FALSE])
    mu <- colMeans(M_tr, na.rm = TRUE); sdv <- apply(M_tr, 2, sd, na.rm = TRUE)
    keep <- is.finite(sdv) & sdv > 0
    pc <- prcomp(M_tr[, keep, drop = FALSE], center = TRUE, scale. = TRUE)
    s_tr <- pc$x[, 1]
    s_te <- as.numeric(predict(pc, newdata = M_te[, keep, drop = FALSE])[, 1])
    # Fix sign consistently on train (positively aligned with row mean of scaled aging columns)
    rm_tr <- rowMeans(scale(M_tr[, keep, drop = FALSE]))
    if (cor(s_tr, rm_tr) < 0) { s_tr <- -s_tr; s_te <- -s_te }
    m2 <- mean(s_tr); s2 <- sd(s_tr); if (!is.finite(s2) || s2 == 0) s2 <- 1
    return(list(tr = (s_tr - m2) / s2, te = (s_te - m2) / s2))
  }
  # Direct single-column features (TE_LTR_log2, TE_LINE_log2, etc.)
  v_tr <- as.numeric(te_df[[axis_name]][tr_idx])
  v_te <- as.numeric(te_df[[axis_name]][te_idx])
  m2 <- mean(v_tr, na.rm = TRUE); s2 <- sd(v_tr, na.rm = TRUE); if (!is.finite(s2) || s2 == 0) s2 <- 1
  list(tr = (v_tr - m2) / s2, te = (v_te - m2) / s2)
}

transform_gerst_axis_infold <- function(axis_name, df, tr_idx, te_idx) {
  if (axis_name == "SIG_IMP_minus_EMK") {
    i_tr <- df$SIG_IMP_Immature_Stem[tr_idx]; i_te <- df$SIG_IMP_Immature_Stem[te_idx]
    e_tr <- df$SIG_EMK_Erythroid_Mega[tr_idx]; e_te <- df$SIG_EMK_Erythroid_Mega[te_idx]
    zi_tr <- (i_tr - mean(i_tr)) / sd(i_tr); zi_te <- (i_te - mean(i_tr)) / sd(i_tr)
    ze_tr <- (e_tr - mean(e_tr)) / sd(e_tr); ze_te <- (e_te - mean(e_tr)) / sd(e_tr)
    d_tr <- zi_tr - ze_tr; d_te <- zi_te - ze_te
    m2 <- mean(d_tr); s2 <- sd(d_tr); if (!is.finite(s2) || s2 == 0) s2 <- 1
    return(list(tr = (d_tr - m2) / s2, te = (d_te - m2) / s2))
  }
  if (axis_name == "DOM_Karimi_Aging_PC1") {
    M_tr <- as.matrix(df[tr_idx, ge_kss_cols, drop = FALSE])
    M_te <- as.matrix(df[te_idx, ge_kss_cols, drop = FALSE])
    sdv <- apply(M_tr, 2, sd, na.rm = TRUE); keep <- is.finite(sdv) & sdv > 0
    pc <- prcomp(M_tr[, keep, drop = FALSE], center = TRUE, scale. = TRUE)
    s_tr <- pc$x[, 1]; s_te <- as.numeric(predict(pc, newdata = M_te[, keep, drop = FALSE])[, 1])
    rm_tr <- rowMeans(scale(M_tr[, keep, drop = FALSE]))
    if (cor(s_tr, rm_tr) < 0) { s_tr <- -s_tr; s_te <- -s_te }
    m2 <- mean(s_tr); s2 <- sd(s_tr); if (!is.finite(s2) || s2 == 0) s2 <- 1
    return(list(tr = (s_tr - m2) / s2, te = (s_te - m2) / s2))
  }
  v_tr <- as.numeric(df[[axis_name]][tr_idx]); v_te <- as.numeric(df[[axis_name]][te_idx])
  m2 <- mean(v_tr, na.rm = TRUE); s2 <- sd(v_tr, na.rm = TRUE); if (!is.finite(s2) || s2 == 0) s2 <- 1
  list(tr = (v_tr - m2) / s2, te = (v_te - m2) / s2)
}

roc_auc <- function(y, score) {
  pos <- score[y == 1]; neg <- score[y == 0]
  if (length(pos) == 0 || length(neg) == 0) return(NA_real_)
  r <- rank(c(pos, neg), ties.method = "average")
  (sum(r[seq_along(pos)]) - length(pos) * (length(pos) + 1) / 2) / (length(pos) * length(neg))
}

cox_cindex <- function(time, status, lp) {
  ok <- is.finite(time) & time > 0 & is.finite(status) & is.finite(lp)
  if (sum(ok) < 5 || sum(status[ok] == 1) < 1) return(c(c = NA_real_, pairs = 0))
  cc <- concordance(Surv(time[ok], status[ok]) ~ lp[ok], reverse = TRUE)
  # total comparable pairs = concordant + discordant + tied.x + tied.xy
  cnt <- cc$count
  pairs <- sum(cnt[c("concordant", "discordant", "tied.x", "tied.xy")], na.rm = TRUE)
  c(c = as.numeric(cc$concordance), pairs = as.numeric(pairs))
}

make_strat_folds <- function(ev, K = 5, seed = 1) {
  set.seed(seed)
  f <- integer(length(ev))
  for (lv in sort(unique(ev))) {
    idx <- sample(which(ev == lv))
    f[idx] <- rep(seq_len(K), length.out = length(idx))
  }
  f
}

# Exact Firth penalized logistic regression (Firth 1993, Jeffreys prior IRLS)
firth_logistic <- function(X, y, maxit = 100, tol = 1e-8) {
  # X should include intercept column 1
  n <- nrow(X); p <- ncol(X)
  beta <- rep(0, p)
  beta[1] <- log((sum(y) + 0.5) / (n - sum(y) + 0.5))
  converged <- FALSE
  for (it in seq_len(maxit)) {
    eta <- as.numeric(X %*% beta)
    mu <- 1 / (1 + exp(-pmin(pmax(eta, -20), 20)))
    w <- pmax(mu * (1 - mu), 1e-10)
    XtW <- t(X) * rep(w, each = p)
    I_mat <- XtW %*% X
    I_inv <- tryCatch(solve(I_mat), error = function(e) solve(I_mat + diag(1e-6, p)))
    # Hat diagonal h_i = w_i * x_i^T I^{-1} x_i
    h <- rowSums((X %*% I_inv) * X) * w
    # Modified score U* = X^T (y - mu + h * (0.5 - mu))
    U_star <- as.numeric(t(X) %*% (y - mu + h * (0.5 - mu)))
    step <- as.numeric(I_inv %*% U_star)
    # Step halving for guaranteed monotone ascent of penalized log-likelihood
    pen_ll <- function(b) {
      e2 <- as.numeric(X %*% b)
      m2 <- 1 / (1 + exp(-pmin(pmax(e2, -20), 20)))
      w2 <- pmax(m2 * (1 - m2), 1e-10)
      I2 <- (t(X) * rep(w2, each = p)) %*% X
      det_info <- determinant(I2, logarithm = TRUE)
      if (det_info$sign <= 0) return(-Inf)
      sum(y * log(pmax(m2, 1e-15)) + (1 - y) * log(pmax(1 - m2, 1e-15))) + 0.5 * as.numeric(det_info$modulus)
    }
    ll_cur <- pen_ll(beta)
    alpha <- 1.0
    while (alpha > 1e-5) {
      b_new <- beta + alpha * step
      if (pen_ll(b_new) >= ll_cur - 1e-10) break
      alpha <- alpha * 0.5
    }
    beta <- beta + alpha * step
    if (max(abs(alpha * step)) < tol) { converged <- TRUE; break }
  }
  eta <- as.numeric(X %*% beta)
  mu <- 1 / (1 + exp(-pmin(pmax(eta, -20), 20)))
  w <- pmax(mu * (1 - mu), 1e-10)
  I_mat <- (t(X) * rep(w, each = p)) %*% X
  I_inv <- tryCatch(solve(I_mat), error = function(e) solve(I_mat + diag(1e-6, p)))
  se <- sqrt(pmax(diag(I_inv), 1e-12))
  z <- beta / se
  pval <- 2 * pnorm(-abs(z))
  ll_pen <- sum(y * log(pmax(mu, 1e-15)) + (1 - y) * log(pmax(1 - mu, 1e-15))) +
    0.5 * as.numeric(determinant(I_mat, logarithm = TRUE)$modulus)
  names(beta) <- names(se) <- names(z) <- names(pval) <- colnames(X)
  list(beta = beta, se = se, z = z, p = pval, pen_ll = ll_pen, converged = converged)
}

# ==============================================================================
# PART 1: M3 — ORTHOGONAL 2x2 ABLATION + EVENT-MATCHED RANDOM-DROP CONTROL
# ==============================================================================
cat("\n=== PART 1: Orthogonal 2x2 Disease-Scope x Deduplication Ablation + Random-Drop Control ===\n")
ab22_rows <- list()
ab22_specs <- list(
  list(coh = "Shiozawa", df = sh_mm, tcol = "LFS_YEARS", ecol = "LFS_STATUS", feat = "DOM_Mature_Myeloid"),
  list(coh = "Shiozawa", df = sh_mm, tcol = "OS_YEARS",  ecol = "OS_STATUS",  feat = "TE_LTR_log2"),
  list(coh = "Gerstung", df = ge_mm, tcol = "LFS_YEARS", ecol = "LFS_STATUS", feat = "SIG_EMK_Erythroid_Mega"),
  list(coh = "Gerstung", df = ge_mm, tcol = "OS_YEARS",  ecol = "OS_STATUS",  feat = "SIG_EMK_Erythroid_Mega")
)

for (sp in ab22_specs) {
  d_all <- sp$df[is.finite(sp$df[[sp$tcol]]) & sp$df[[sp$tcol]] > 0 & is.finite(sp$df[[sp$ecol]]) & is.finite(sp$df[[sp$feat]]), ]
  cells <- list(
    All_WithOverlap   = d_all,
    All_Deduplicated  = d_all[d_all$is_ipssm_overlap == 0, ],
    PureMDS_WithOverlap  = d_all[d_all$is_pure_mds_v2 == 1, ],
    PureMDS_Deduplicated = d_all[d_all$is_pure_mds_v2 == 1 & d_all$is_ipssm_overlap == 0, ]
  )
  fit_cell <- function(dc) {
    x <- as.numeric(scale(dc[[sp$feat]]))
    f0 <- coxph(Surv(dc[[sp$tcol]], dc[[sp$ecol]]) ~ dc$IPSSMscore_mean)
    f1 <- coxph(Surv(dc[[sp$tcol]], dc[[sp$ecol]]) ~ dc$IPSSMscore_mean + x)
    s1 <- summary(f1)
    lrt <- as.numeric(anova(f0, f1, test = "Chisq")[2, grep("^P", colnames(anova(f0, f1, test = "Chisq")))[1]])
    c0 <- cox_cindex(dc[[sp$tcol]], dc[[sp$ecol]], predict(f0, type = "lp"))["c"]
    c1 <- cox_cindex(dc[[sp$tcol]], dc[[sp$ecol]], predict(f1, type = "lp"))["c"]
    c(n = nrow(dc), ev = sum(dc[[sp$ecol]] == 1), loghr = unname(s1$coefficients["x", "coef"]),
      hr = unname(s1$conf.int["x", 1]), lo = unname(s1$conf.int["x", 3]), hi = unname(s1$conf.int["x", 4]),
      lrt_p = lrt, c0 = unname(c0), c1 = unname(c1))
  }
  res_c <- lapply(cells, fit_cell)

  # Random drop control (B=500) matching exact N & events dropped from PureMDS_WithOverlap -> PureMDS_Deduplicated
  # and from All_Deduplicated -> PureMDS_Deduplicated
  rand_drop_pct <- function(parent_df, child_res, seed_i) {
    set.seed(seed_i)
    n_drop_ev <- sum(parent_df[[sp$ecol]] == 1) - as.integer(child_res["ev"])
    n_drop_ne <- sum(parent_df[[sp$ecol]] == 0) - (as.integer(child_res["n"]) - as.integer(child_res["ev"]))
    if (n_drop_ev + n_drop_ne <= 0) return(NA_real_)
    idx_ev <- which(parent_df[[sp$ecol]] == 1); idx_ne <- which(parent_df[[sp$ecol]] == 0)
    obs_dlhr <- as.numeric(child_res["loghr"]) - as.numeric(fit_cell(parent_df)["loghr"])
    B <- 500; sim_d <- numeric(B)
    for (b in seq_len(B)) {
      drop_i <- c(if (n_drop_ev > 0) sample(idx_ev, n_drop_ev) else integer(0),
                  if (n_drop_ne > 0) sample(idx_ne, n_drop_ne) else integer(0))
      sub_b <- parent_df[-drop_i, , drop = FALSE]
      sim_d[b] <- tryCatch(as.numeric(fit_cell(sub_b)["loghr"]) - as.numeric(fit_cell(parent_df)["loghr"]), error = function(e) NA_real_)
    }
    sim_d <- sim_d[is.finite(sim_d)]
    round(mean(abs(sim_d) >= abs(obs_dlhr)), 4)
  }

  p_rand_dedup <- rand_drop_pct(cells$PureMDS_WithOverlap, res_c$PureMDS_Deduplicated, 7101)
  p_rand_scope <- rand_drop_pct(cells$All_Deduplicated, res_c$PureMDS_Deduplicated, 7201)

  for (cn in names(cells)) {
    rc <- res_c[[cn]]
    ab22_rows[[length(ab22_rows) + 1]] <- data.frame(
      cohort = sp$coh, endpoint = sp$tcol, feature = sp$feat, cell = cn,
      n = as.integer(rc["n"]), events = as.integer(rc["ev"]),
      adj_HR = round(rc["hr"], 4), HR_lo = round(rc["lo"], 4), HR_hi = round(rc["hi"], 4),
      LRT_p = signif(rc["lrt_p"], 4), C_base = round(rc["c0"], 4), C_new = round(rc["c1"], 4),
      rand_drop_emp_p_dedup_fixed_pure = if (cn == "PureMDS_Deduplicated") p_rand_dedup else NA_real_,
      rand_drop_emp_p_scope_fixed_dedup = if (cn == "PureMDS_Deduplicated") p_rand_scope else NA_real_,
      stringsAsFactors = FALSE
    )
  }
}
ab22_df <- do.call(rbind, ab22_rows)
write.csv(ab22_df, file.path(out_dir, "10_orthogonal_2x2_ablation.csv"), row.names = FALSE)
print(ab22_df[, c("cohort", "endpoint", "feature", "cell", "n", "events", "adj_HR", "LRT_p", "rand_drop_emp_p_dedup_fixed_pure", "rand_drop_emp_p_scope_fixed_dedup")])

# ==============================================================================
# PART 2: F2, M10, M13, D1 A — UNIFIED PURE-MDS COX + ZPH, COMPETING RISKS, FIRTH, SI STOUFFER
# ==============================================================================
cat("\n=== PART 2: Unified Pure-MDS Single-Cohort Inference, cox.zph, Competing Risks & Firth Logistic ===\n")

sh_axes <- c("DOM_Mature_Myeloid", "DOM_Stem_Progenitor", "DOM_Stem_minus_Myeloid",
             "DOM_Tcell_Effector_TIS", "DOM_Tcell_Exhaustion", "TE_LTR_log2", "TE_LINE_log2",
             "DOM_Aging_Inflam_PC1")
ge_axes <- c("SIG_EMK_Erythroid_Mega", "SIG_IMP_Immature_Stem", "SIG_IMP_minus_EMK",
             "SIG_IFN_AntigenPres", "SIG_Immune_Checkpoint_Exhaust", "SIG_Proliferation_CellCycle",
             "SIG_LSC17_fixed", "DOM_Karimi_Aging_PC1")

cox_rows <- list()
for (scope_lbl in c("Pure_MDS_NonOv", "Mixed_Myeloid_NonOv")) {
  sh_s <- if (scope_lbl == "Pure_MDS_NonOv") sh_mm[sh_mm$is_pure_mds_v2 == 1 & sh_mm$is_ipssm_overlap == 0, ] else sh_mm[sh_mm$is_ipssm_overlap == 0, ]
  ge_s <- if (scope_lbl == "Pure_MDS_NonOv") ge_mm[ge_mm$is_pure_mds_v2 == 1 & ge_mm$is_ipssm_overlap == 0, ] else ge_mm[ge_mm$is_ipssm_overlap == 0, ]

  for (coh_spec in list(
    list(name = "Shiozawa_BMMNC", df = sh_s, ep = "LFS", tc = "LFS_YEARS", ec = "LFS_STATUS", axes = sh_axes),
    list(name = "Shiozawa_BMMNC", df = sh_s, ep = "OS",  tc = "OS_YEARS",  ec = "OS_STATUS",  axes = sh_axes),
    list(name = "Gerstung_CD34",  df = ge_s, ep = "LFS", tc = "LFS_YEARS", ec = "LFS_STATUS", axes = ge_axes),
    list(name = "Gerstung_CD34",  df = ge_s, ep = "OS",  tc = "OS_YEARS",  ec = "OS_STATUS",  axes = ge_axes)
  )) {
    d <- coh_spec$df[is.finite(coh_spec$df[[coh_spec$tc]]) & coh_spec$df[[coh_spec$tc]] > 0 & is.finite(coh_spec$df[[coh_spec$ec]]), ]
    for (scen in c("best", "mean", "worst")) {
      sc_col <- paste0("IPSSMscore_", scen)
      lrt_ps <- numeric(length(coh_spec$axes))
      tmp_rows <- list()
      for (j in seq_along(coh_spec$axes)) {
        ax <- coh_spec$axes[j]
        x <- as.numeric(scale(d[[ax]]))
        s_ip <- d[[sc_col]]
        f0 <- coxph(Surv(d[[coh_spec$tc]], d[[coh_spec$ec]]) ~ s_ip)
        f1 <- coxph(Surv(d[[coh_spec$tc]], d[[coh_spec$ec]]) ~ s_ip + x)
        s1 <- summary(f1)
        lrt_p <- as.numeric(anova(f0, f1, test = "Chisq")[2, grep("^P", colnames(anova(f0, f1, test = "Chisq")))[1]])
        lrt_ps[j] <- lrt_p
        zph <- tryCatch(cox.zph(f1)$table, error = function(e) NULL)
        zph_ip <- if (!is.null(zph)) signif(zph["s_ip", "p"], 4) else NA_real_
        zph_x  <- if (!is.null(zph)) signif(zph["x", "p"], 4) else NA_real_
        zph_gl <- if (!is.null(zph)) signif(zph["GLOBAL", "p"], 4) else NA_real_
        tmp_rows[[j]] <- data.frame(
          scope = scope_lbl, cohort = coh_spec$name, endpoint = coh_spec$ep, scenario = scen,
          feature = ax, n = nrow(d), events = sum(d[[coh_spec$ec]] == 1),
          adj_HR = round(s1$conf.int["x", 1], 4), HR_lo = round(s1$conf.int["x", 3], 4), HR_hi = round(s1$conf.int["x", 4], 4),
          z_wald = round(s1$coefficients["x", "z"], 4), wald_p = signif(s1$coefficients["x", 5], 4),
          LRT_p = signif(lrt_p, 4), BH_FDR_q = NA_real_,
          zph_ipssm_p = zph_ip, zph_feature_p = zph_x, zph_global_p = zph_gl,
          stringsAsFactors = FALSE
        )
      }
      qs <- p.adjust(lrt_ps, method = "BH")
      for (j in seq_along(tmp_rows)) {
        tmp_rows[[j]]$BH_FDR_q <- signif(qs[j], 4)
        cox_rows[[length(cox_rows) + 1]] <- tmp_rows[[j]]
      }
    }
  }
}
cox_df <- do.call(rbind, cox_rows)
write.csv(cox_df, file.path(out_dir, "11_pure_mds_single_cohort_cox_and_zph.csv"), row.names = FALSE)
cat("Pure-MDS mean-scenario Cox + cox.zph key rows:\n")
print(cox_df[cox_df$scope == "Pure_MDS_NonOv" & cox_df$scenario == "mean" &
             cox_df$feature %in% c("DOM_Mature_Myeloid", "DOM_Stem_Progenitor", "DOM_Tcell_Effector_TIS", "TE_LTR_log2", "SIG_EMK_Erythroid_Mega", "SIG_IMP_minus_EMK", "SIG_LSC17_fixed"),
             c("cohort", "endpoint", "feature", "n", "events", "adj_HR", "LRT_p", "BH_FDR_q", "zph_global_p")])

# 2B. Shiozawa Pure Non-Ov Competing Risks (AML transformation [1] vs Non-AML Death [2] at time LFS_YEARS)
sh_cr <- sh_mm[sh_mm$is_pure_mds_v2 == 1 & sh_mm$is_ipssm_overlap == 0 & is.finite(sh_mm$LFS_YEARS) & sh_mm$LFS_YEARS > 0, ]
sh_cr$cr_status <- ifelse(sh_cr$AML_STATUS == 1, 1L, ifelse(sh_cr$OS_STATUS == 1, 2L, 0L))
cat(sprintf("\nShiozawa PureNonOv competing-risk status (n=%d): Censored=%d, AML=%d, Non-AML Death=%d\n",
            nrow(sh_cr), sum(sh_cr$cr_status == 0), sum(sh_cr$cr_status == 1), sum(sh_cr$cr_status == 2)))
cr_rows <- list()
for (ax in c("DOM_Mature_Myeloid", "DOM_Stem_Progenitor", "DOM_Tcell_Effector_TIS", "TE_LTR_log2", "TE_LINE_log2", "DOM_Aging_Inflam_PC1")) {
  x <- as.numeric(scale(sh_cr[[ax]]))
  cov_mat <- cbind(IPSSM = sh_cr$IPSSMscore_mean, feat = x)
  # Fine-Gray subdistribution hazard for AML (failcode = 1)
  fg <- crr(ftime = sh_cr$LFS_YEARS, fstatus = sh_cr$cr_status, cov1 = cov_mat, failcode = 1, cencode = 0)
  fg_s <- summary(fg)$coef
  # Cause-specific Cox for AML (censoring non-AML death)
  cs <- summary(coxph(Surv(sh_cr$LFS_YEARS, sh_cr$cr_status == 1) ~ sh_cr$IPSSMscore_mean + x))
  # Fine-Gray for competing non-AML death (failcode = 2)
  fg2 <- tryCatch(summary(crr(ftime = sh_cr$LFS_YEARS, fstatus = sh_cr$cr_status, cov1 = cov_mat, failcode = 2, cencode = 0))$coef, error = function(e) NULL)
  cr_rows[[length(cr_rows) + 1]] <- data.frame(
    feature = ax, n = nrow(sh_cr), aml_events = sum(sh_cr$cr_status == 1), non_aml_deaths = sum(sh_cr$cr_status == 2),
    FG_AML_sHR = round(exp(fg_s["feat", "coef"]), 4),
    FG_AML_lo = round(exp(fg_s["feat", "coef"] - 1.96 * fg_s["feat", "se(coef)"]), 4),
    FG_AML_hi = round(exp(fg_s["feat", "coef"] + 1.96 * fg_s["feat", "se(coef)"]), 4),
    FG_AML_p = signif(fg_s["feat", "p-value"], 4),
    CS_AML_HR = round(cs$conf.int["x", 1], 4), CS_AML_p = signif(cs$coefficients["x", 5], 4),
    FG_NonAMLDeath_sHR = if (!is.null(fg2)) round(exp(fg2["feat", "coef"]), 4) else NA_real_,
    FG_NonAMLDeath_p = if (!is.null(fg2)) signif(fg2["feat", "p-value"], 4) else NA_real_,
    stringsAsFactors = FALSE
  )
}
cr_df <- do.call(rbind, cr_rows)
write.csv(cr_df, file.path(out_dir, "12_shiozawa_competing_risks.csv"), row.names = FALSE)
print(cr_df[, c("feature", "aml_events", "non_aml_deaths", "FG_AML_sHR", "FG_AML_p", "CS_AML_HR", "CS_AML_p")])

# 2C. TRIAGE Pure MDS (n=166, 30 MDSp) — Exact Firth Penalized Logistic vs Standard GLM
tr_p <- tr_mm[tr_mm$is_pure_mds_v2 == 1, ]
stopifnot(nrow(tr_p) == 166, sum(tr_p$y_prog == 1) == 30)
mut_cols <- paste0("m_", c("SF3B1", "SRSF2", "U2AF1", "TET2", "DNMT3A", "ASXL1", "RUNX1", "IDH1", "IDH2", "EZH2"))
tr_axes <- c("SIG_IMP_Immature_Stem", "SIG_EMK_Erythroid_Mega", "SIG_IMP_minus_EMK",
             "SIG_Tcell_Effector_TIS", "SIG_Immune_Checkpoint_Exhaust", "SIG_LSC17_fixed")

firth_rows <- list()
for (adj_mode in c("Univariate", "RAEB1_only", "RAEB1_plus_10Mut")) {
  covs <- if (adj_mode == "Univariate") character(0) else if (adj_mode == "RAEB1_only") c("is_RAEB1") else c("is_RAEB1", mut_cols)
  for (ax in tr_axes) {
    x <- as.numeric(scale(tr_p[[ax]]))
    d_tmp <- tr_p; d_tmp$x_ax <- x
    form_str <- paste("y_prog ~", paste(c(covs, "x_ax"), collapse = " + "))
    g_fit <- suppressWarnings(glm(as.formula(form_str), data = d_tmp, family = binomial()))
    g0 <- if (length(covs) == 0) glm(y_prog ~ 1, data = d_tmp, family = binomial()) else suppressWarnings(glm(as.formula(paste("y_prog ~", paste(covs, collapse = " + "))), data = d_tmp, family = binomial()))
    g_lrt <- as.numeric(anova(g0, g_fit, test = "Chisq")[2, grep("^P", colnames(anova(g0, g_fit, test = "Chisq")))[1]])
    gs <- summary(g_fit)$coefficients["x_ax", ]

    X1 <- model.matrix(as.formula(form_str), data = d_tmp)
    X0 <- if (length(covs) == 0) matrix(1, nrow = nrow(d_tmp), ncol = 1, dimnames = list(NULL, "(Intercept)")) else model.matrix(as.formula(paste("y_prog ~", paste(covs, collapse = " + "))), data = d_tmp)
    fl1 <- firth_logistic(X1, d_tmp$y_prog)
    fl0 <- firth_logistic(X0, d_tmp$y_prog)
    firth_lrt_p <- 1 - pchisq(max(0, 2 * (fl1$pen_ll - fl0$pen_ll)), df = 1)
    idh1_glm_or <- if ("m_IDH1" %in% names(coef(g_fit))) round(exp(coef(g_fit)["m_IDH1"]), 6) else NA_real_
    idh1_firth_or <- if ("m_IDH1" %in% names(fl1$beta)) round(exp(fl1$beta["m_IDH1"]), 4) else NA_real_

    firth_rows[[length(firth_rows) + 1]] <- data.frame(
      cohort = "TRIAGE_PureMDS_166", adjustment = adj_mode, feature = ax,
      n = nrow(d_tmp), events = sum(d_tmp$y_prog == 1),
      GLM_OR = round(exp(gs["Estimate"]), 4),
      GLM_lo = round(exp(gs["Estimate"] - 1.96 * gs["Std. Error"]), 4),
      GLM_hi = round(exp(gs["Estimate"] + 1.96 * gs["Std. Error"]), 4),
      GLM_z = round(gs["z value"], 4), GLM_wald_p = signif(gs["Pr(>|z|)"], 4), GLM_LRT_p = signif(g_lrt, 4),
      Firth_OR = round(exp(fl1$beta["x_ax"]), 4),
      Firth_lo = round(exp(fl1$beta["x_ax"] - 1.96 * fl1$se["x_ax"]), 4),
      Firth_hi = round(exp(fl1$beta["x_ax"] + 1.96 * fl1$se["x_ax"]), 4),
      Firth_z = round(fl1$z["x_ax"], 4), Firth_wald_p = signif(fl1$p["x_ax"], 4),
      Firth_penLRT_p = signif(firth_lrt_p, 4), Firth_converged = fl1$converged,
      IDH1_GLM_OR = idh1_glm_or, IDH1_Firth_OR = idh1_firth_or,
      stringsAsFactors = FALSE
    )
  }
}
firth_df <- do.call(rbind, firth_rows)
write.csv(firth_df, file.path(out_dir, "13_triage_firth_vs_glm.csv"), row.names = FALSE)
cat("\nTRIAGE Pure MDS (n=166, 30 MDSp) Firth vs GLM key rows:\n")
print(firth_df[firth_df$adjustment == "RAEB1_plus_10Mut",
               c("feature", "GLM_OR", "GLM_LRT_p", "Firth_OR", "Firth_wald_p", "IDH1_GLM_OR", "IDH1_Firth_OR")])

# 2D. SI 4-cell Stouffer sensitivity table (D1 A: STRICTLY NO cross-lineage pooled HR!)
st_rows <- list()
get_cox_z <- function(coh, ep, feat) {
  r <- cox_df[cox_df$scope == "Pure_MDS_NonOv" & cox_df$cohort == coh & cox_df$endpoint == ep & cox_df$scenario == "mean" & cox_df$feature == feat, ]
  c(z = r$z_wald[1], ev = r$events[1], n = r$n[1])
}
get_tr_z <- function(adj, feat, use_firth = FALSE) {
  r <- firth_df[firth_df$adjustment == adj & firth_df$feature == feat, ]
  c(z = if (use_firth) r$Firth_z[1] else r$GLM_z[1], ev = r$events[1], n = r$n[1])
}

for (sh_ep in c("LFS", "OS")) {
  for (tr_adj in c("RAEB1_only", "RAEB1_plus_10Mut")) {
    for (m_type in c("Standard_GLM", "Firth_Penalized")) {
      use_f <- (m_type == "Firth_Penalized")
      s_tis <- get_cox_z("Shiozawa_BMMNC", sh_ep, "DOM_Tcell_Effector_TIS")
      t_tis <- get_tr_z(tr_adj, "SIG_Tcell_Effector_TIS", use_f)
      w1 <- sqrt(s_tis["ev"]); w2 <- sqrt(t_tis["ev"])
      z_comb <- (w1 * s_tis["z"] + w2 * t_tis["z"]) / sqrt(w1^2 + w2^2)
      st_rows[[length(st_rows) + 1]] <- data.frame(
        axis = "BMMNC_Tcell_Effector_TIS_2Cohort", shiozawa_endpoint = sh_ep, triage_adjustment = tr_adj,
        triage_method = m_type, total_n = as.integer(s_tis["n"] + t_tis["n"]),
        total_events = as.integer(s_tis["ev"] + t_tis["ev"]),
        Z_shiozawa = round(s_tis["z"], 3), Z_triage = round(t_tis["z"], 3),
        Stouffer_Z = round(z_comb, 4), Stouffer_two_sided_p = signif(2 * pnorm(-abs(z_comb)), 4),
        stringsAsFactors = FALSE
      )
    }
  }
}
st_df <- do.call(rbind, st_rows)
write.csv(st_df, file.path(out_dir, "14_stouffer_4cell_sensitivity_si.csv"), row.names = FALSE)
cat("\nSI 4-cell TIS Stouffer sensitivity (Pure MDS, Standard GLM & Firth):\n")
print(st_df[, c("shiozawa_endpoint", "triage_adjustment", "triage_method", "Stouffer_Z", "Stouffer_two_sided_p")])

# ==============================================================================
# PART 3: SHARED 20x5 FOLDS, IN-FOLD PREPROC, OOF ARTIFACT, PAIRED SINGLE vs RIDGE,
#         ID-GROUPED FULL-REFIT BOOTSTRAP, MATCHED RANDOM NULL, CALIBRATION & 11-THR DCA
# ==============================================================================
cat("\n=== PART 3: Unified Shared-Fold OOF Benchmark, OOF Artifact & Tiered Uncertainty ===\n")

# Prepare 5 pure-MDS modeling datasets with saved shared 20x5 outer folds
R_REP <- 20; K_FOLD <- 5
sh_lfs <- sh_mm[sh_mm$is_pure_mds_v2 == 1 & sh_mm$is_ipssm_overlap == 0 & is.finite(sh_mm$LFS_YEARS) & sh_mm$LFS_YEARS > 0 & is.finite(sh_mm$LFS_STATUS), ]
sh_lfs_raw <- sh_raw_tx[match(sh_lfs$ID, sh_raw_tx$ID), ]
sh_os  <- sh_mm[sh_mm$is_pure_mds_v2 == 1 & sh_mm$is_ipssm_overlap == 0 & is.finite(sh_mm$OS_YEARS)  & sh_mm$OS_YEARS  > 0 & is.finite(sh_mm$OS_STATUS), ]
sh_os_raw  <- sh_raw_tx[match(sh_os$ID, sh_raw_tx$ID), ]
ge_lfs <- ge_mm[ge_mm$is_pure_mds_v2 == 1 & ge_mm$is_ipssm_overlap == 0 & is.finite(ge_mm$LFS_YEARS) & ge_mm$LFS_YEARS > 0 & is.finite(ge_mm$LFS_STATUS), ]
ge_os  <- ge_mm[ge_mm$is_pure_mds_v2 == 1 & ge_mm$is_ipssm_overlap == 0 & is.finite(ge_mm$OS_YEARS)  & ge_mm$OS_YEARS  > 0 & is.finite(ge_mm$OS_STATUS), ]

build_fold_mat <- function(ev, base_seed) {
  fm <- matrix(0L, nrow = length(ev), ncol = R_REP)
  for (r in seq_len(R_REP)) fm[, r] <- make_strat_folds(ev, K = K_FOLD, seed = base_seed + r)
  fm
}
folds_list <- list(
  Shiozawa_PureNonOv_LFS = build_fold_mat(sh_lfs$LFS_STATUS, 26000),
  Shiozawa_PureNonOv_OS  = build_fold_mat(sh_os$OS_STATUS,   27000),
  Gerstung_PureNonOv_LFS = build_fold_mat(ge_lfs$LFS_STATUS, 28000),
  Gerstung_PureNonOv_OS  = build_fold_mat(ge_os$OS_STATUS,   29000),
  TRIAGE_PureMDS_166     = build_fold_mat(tr_p$y_prog,       30000)
)
# Save shared outer folds
fold_export <- do.call(rbind, lapply(names(folds_list), function(nm) {
  fm <- folds_list[[nm]]
  ids <- if (nm == "Shiozawa_PureNonOv_LFS") sh_lfs$ID else if (nm == "Shiozawa_PureNonOv_OS") sh_os$ID else if (nm == "Gerstung_PureNonOv_LFS") ge_lfs$ID else if (nm == "Gerstung_PureNonOv_OS") ge_os$ID else tr_p$UPN
  df <- data.frame(cohort = nm, ID = ids, fm, stringsAsFactors = FALSE)
  colnames(df)[-(1:2)] <- paste0("Rep", seq_len(R_REP))
  df
}))
write.csv(fold_export, file.path(out_dir, "15_shared_outer_folds.csv"), row.names = FALSE)

# --- 3A. OOF Evaluation Artifact Dissection (TRIAGE RAEB-1 + 500-run simulation, M6 & M_new2) ---
cat("--- 3A. TRIAGE OOF Artifact Audit & 500-Run Simulation ---\n")
y_tr <- tr_p$y_prog; r1_tr <- tr_p$is_RAEB1
emp_auc_r1 <- roc_auc(y_tr, r1_tr)
# Evaluate RAEB1_only on exact saved 20x5 folds
fm_tr <- folds_list$TRIAGE_PureMDS_166
p_r1_mat <- matrix(NA_real_, nrow(tr_p), R_REP)
wf_auc_r1 <- numeric(R_REP)
for (r in seq_len(R_REP)) {
  p_r <- numeric(nrow(tr_p)); f_aucs <- numeric(K_FOLD)
  for (k in seq_len(K_FOLD)) {
    tr_i <- fm_tr[, r] != k; te_i <- fm_tr[, r] == k
    m0 <- glm(y_prog ~ is_RAEB1, data = tr_p[tr_i, ], family = binomial())
    p_te <- predict(m0, newdata = tr_p[te_i, ], type = "response")
    p_r[te_i] <- p_te
    f_aucs[k] <- roc_auc(y_tr[te_i], p_te)
  }
  p_r1_mat[, r] <- p_r
  wf_auc_r1[r] <- mean(f_aucs, na.rm = TRUE)
}
pooled_auc_r1 <- roc_auc(y_tr, rowMeans(p_r1_mat))
rep_pooled_auc_r1 <- apply(p_r1_mat, 2, function(pr) roc_auc(y_tr, pr))

# 500-run independent stratified 20x5 CV simulation demonstrating tie-breaking inversion
set.seed(20261225)
N_SIM <- 500
sim_pooled_avg <- numeric(N_SIM)
sim_within_fold <- numeric(N_SIM)
for (s in seq_len(N_SIM)) {
  p_sum <- numeric(nrow(tr_p)); wf_s <- numeric(R_REP)
  for (r in seq_len(R_REP)) {
    fl <- make_strat_folds(y_tr, K = 5, seed = 100000 + s * 30 + r)
    pr <- numeric(nrow(tr_p)); fa <- numeric(5)
    for (k in 1:5) {
      ti <- fl != k; te <- fl == k
      # Fast closed-form binary logistic MLE = stratum event rate in training fold!
      p0_hat <- mean(y_tr[ti & r1_tr == 0])
      p1_hat <- mean(y_tr[ti & r1_tr == 1])
      pte <- ifelse(r1_tr[te] == 1, p1_hat, p0_hat)
      pr[te] <- pte
      fa[k] <- roc_auc(y_tr[te], pte)
    }
    p_sum <- p_sum + pr
    wf_s[r] <- mean(fa)
  }
  sim_pooled_avg[s] <- roc_auc(y_tr, p_sum / R_REP)
  sim_within_fold[s] <- mean(wf_s)
}
art_df <- data.frame(
  cohort = "TRIAGE_PureMDS_166",
  model = "RAEB1_Binary_Only",
  n = nrow(tr_p), events = sum(y_tr == 1),
  n_raeb1_pos = sum(r1_tr == 1), ev_raeb1_pos = sum(r1_tr == 1 & y_tr == 1),
  fixed_empirical_AUC = round(emp_auc_r1, 4),
  saved_20x5_within_fold_mean_AUC = round(mean(wf_auc_r1), 4),
  saved_20x5_rep_pooled_mean_AUC = round(mean(rep_pooled_auc_r1), 4),
  saved_20x5_pooled_avg_OOF_AUC = round(pooled_auc_r1, 4),
  sim500_within_fold_mean = round(mean(sim_within_fold), 4),
  sim500_pooled_avg_mean = round(mean(sim_pooled_avg), 4),
  sim500_pooled_avg_median = round(median(sim_pooled_avg), 4),
  sim500_pooled_avg_p025 = round(as.numeric(quantile(sim_pooled_avg, 0.025)), 4),
  sim500_pooled_avg_p975 = round(as.numeric(quantile(sim_pooled_avg, 0.975)), 4),
  bias_pooled_minus_empirical = round(pooled_auc_r1 - emp_auc_r1, 4),
  stringsAsFactors = FALSE
)
write.csv(art_df, file.path(out_dir, "16_oof_artifact_audit_and_sim.csv"), row.names = FALSE)
print(art_df[, c("fixed_empirical_AUC", "saved_20x5_within_fold_mean_AUC", "saved_20x5_pooled_avg_OOF_AUC", "sim500_pooled_avg_mean", "sim500_pooled_avg_p025", "sim500_pooled_avg_p975")])

# --- 3B. Cox Within-Fold Weighted vs Pooled OOF C-index + Paired Single vs Nested Ridge + Tiered Uncertainty ---
cat("\n--- 3B. Cox & TRIAGE Unified Same-Fold OOF Benchmark (Strict In-Fold Preproc + ID-Grouped Full-Refit Bootstrap) ---\n")

# Helper: Evaluate one Cox single axis on saved 20x5 folds (both within-fold weighted C and pooled OOF C)
run_cox_single_cv <- function(df, raw_tx_df, coh_type, tcol, ecol, axis_name, fold_mat) {
  n <- nrow(df); R <- ncol(fold_mat); K <- max(fold_mat)
  lp0_mat <- matrix(NA_real_, n, R); lp1_mat <- matrix(NA_real_, n, R)
  wf_c0_rep <- numeric(R); wf_c1_rep <- numeric(R)
  pool_c0_rep <- numeric(R); pool_c1_rep <- numeric(R)
  for (r in seq_len(R)) {
    lp0 <- numeric(n); lp1 <- numeric(n)
    num0 <- 0; num1 <- 0; den <- 0
    for (k in seq_len(K)) {
      tr_i <- which(fold_mat[, r] != k); te_i <- which(fold_mat[, r] == k)
      tf <- if (coh_type == "shio") transform_shio_axis_infold(axis_name, raw_tx_df, df, tr_i, te_i) else transform_gerst_axis_infold(axis_name, df, tr_i, te_i)
      dtr <- data.frame(tm = df[[tcol]][tr_i], ev = df[[ecol]][tr_i], ip = df$IPSSMscore_mean[tr_i], ax = tf$tr)
      dte <- data.frame(ip = df$IPSSMscore_mean[te_i], ax = tf$te)
      f0 <- coxph(Surv(tm, ev) ~ ip, data = dtr)
      f1 <- coxph(Surv(tm, ev) ~ ip + ax, data = dtr)
      # Center linear predictor cleanly using fixed reference (zero)
      p0 <- as.numeric(predict(f0, newdata = dte, type = "lp", reference = "zero"))
      p1 <- as.numeric(predict(f1, newdata = dte, type = "lp", reference = "zero"))
      lp0[te_i] <- p0; lp1[te_i] <- p1
      c0_k <- cox_cindex(df[[tcol]][te_i], df[[ecol]][te_i], p0)
      c1_k <- cox_cindex(df[[tcol]][te_i], df[[ecol]][te_i], p1)
      if (is.finite(c0_k["c"]) && is.finite(c1_k["c"]) && c0_k["pairs"] > 0) {
        num0 <- num0 + c0_k["c"] * c0_k["pairs"]
        num1 <- num1 + c1_k["c"] * c1_k["pairs"]
        den  <- den + c0_k["pairs"]
      }
    }
    lp0_mat[, r] <- lp0; lp1_mat[, r] <- lp1
    wf_c0_rep[r] <- if (den > 0) num0 / den else NA_real_
    wf_c1_rep[r] <- if (den > 0) num1 / den else NA_real_
    pool_c0_rep[r] <- cox_cindex(df[[tcol]], df[[ecol]], lp0)["c"]
    pool_c1_rep[r] <- cox_cindex(df[[tcol]], df[[ecol]], lp1)["c"]
  }
  lp0_avg <- rowMeans(lp0_mat); lp1_avg <- rowMeans(lp1_mat)
  list(
    fixed_raw_ipssm_C = unname(cox_cindex(df[[tcol]], df[[ecol]], df$IPSSMscore_mean)["c"]),
    wf_c0 = mean(wf_c0_rep, na.rm = TRUE), wf_c1 = mean(wf_c1_rep, na.rm = TRUE),
    wf_dc_rep = wf_c1_rep - wf_c0_rep,
    pool_c0_avg = unname(cox_cindex(df[[tcol]], df[[ecol]], lp0_avg)["c"]),
    pool_c1_avg = unname(cox_cindex(df[[tcol]], df[[ecol]], lp1_avg)["c"]),
    pool_dc_rep = pool_c1_rep - pool_c0_rep,
    lp0_avg = lp0_avg, lp1_avg = lp1_avg
  )
}

# Helper: ID-grouped full-pipeline patient-level bootstrap (B=200, ZERO cross-fold patient leakage per M_new5!)
run_cox_id_grouped_bootstrap <- function(df, raw_tx_df, coh_type, tcol, ecol, axis_name, B = 200, seed = 41000) {
  set.seed(seed)
  n <- nrow(df)
  dc_wf <- numeric(B); dc_pool <- numeric(B)
  for (b in seq_len(B)) {
    # Draw patients with replacement; assign outer folds AT UNIQUE ORIGINAL PATIENT ID LEVEL
    # so copies of the same patient NEVER split across train and test!
    idx_b <- sample.int(n, n, replace = TRUE)
    if (sum(df[[ecol]][idx_b] == 1) < 5) { dc_wf[b] <- NA_real_; dc_pool[b] <- NA_real_; next }
    uniq_ids <- unique(idx_b)
    uniq_ev  <- df[[ecol]][uniq_ids]
    u_folds  <- make_strat_folds(uniq_ev, K = 5, seed = seed + b)
    id_to_f  <- setNames(u_folds, as.character(uniq_ids))
    f_b      <- as.integer(id_to_f[as.character(idx_b)])
    d_b      <- df[idx_b, , drop = FALSE]
    r_b      <- if (!is.null(raw_tx_df)) raw_tx_df[idx_b, , drop = FALSE] else NULL

    lp0 <- rep(NA_real_, n); lp1 <- rep(NA_real_, n)
    num0 <- 0; num1 <- 0; den <- 0
    ok_b <- TRUE
    for (k in 1:5) {
      tr_i <- which(f_b != k); te_i <- which(f_b == k)
      if (length(te_i) < 3 || sum(d_b[[ecol]][tr_i] == 1) < 3) { ok_b <- FALSE; break }
      tf <- tryCatch(
        if (coh_type == "shio") transform_shio_axis_infold(axis_name, r_b, d_b, tr_i, te_i) else transform_gerst_axis_infold(axis_name, d_b, tr_i, te_i),
        error = function(e) NULL
      )
      if (is.null(tf) || any(!is.finite(tf$tr)) || any(!is.finite(tf$te))) { ok_b <- FALSE; break }
      dtr <- data.frame(tm = d_b[[tcol]][tr_i], ev = d_b[[ecol]][tr_i], ip = d_b$IPSSMscore_mean[tr_i], ax = tf$tr)
      dte <- data.frame(ip = d_b$IPSSMscore_mean[te_i], ax = tf$te)
      f0 <- tryCatch(coxph(Surv(tm, ev) ~ ip, data = dtr), error = function(e) NULL)
      f1 <- tryCatch(coxph(Surv(tm, ev) ~ ip + ax, data = dtr), error = function(e) NULL)
      if (is.null(f0) || is.null(f1)) { ok_b <- FALSE; break }
      p0 <- as.numeric(predict(f0, newdata = dte, type = "lp", reference = "zero"))
      p1 <- as.numeric(predict(f1, newdata = dte, type = "lp", reference = "zero"))
      lp0[te_i] <- p0; lp1[te_i] <- p1
      c0_k <- cox_cindex(d_b[[tcol]][te_i], d_b[[ecol]][te_i], p0)
      c1_k <- cox_cindex(d_b[[tcol]][te_i], d_b[[ecol]][te_i], p1)
      if (is.finite(c0_k["c"]) && is.finite(c1_k["c"]) && c0_k["pairs"] > 0) {
        num0 <- num0 + c0_k["c"] * c0_k["pairs"]; num1 <- num1 + c1_k["c"] * c1_k["pairs"]; den <- den + c0_k["pairs"]
      }
    }
    if (ok_b && den > 0) {
      dc_wf[b] <- (num1 - num0) / den
      dc_pool[b] <- cox_cindex(d_b[[tcol]], d_b[[ecol]], lp1)["c"] - cox_cindex(d_b[[tcol]], d_b[[ecol]], lp0)["c"]
    } else {
      dc_wf[b] <- NA_real_; dc_pool[b] <- NA_real_
    }
  }
  dc_wf <- dc_wf[is.finite(dc_wf)]; dc_pool <- dc_pool[is.finite(dc_pool)]
  list(
    n_valid = length(dc_wf),
    wf_lo = round(as.numeric(quantile(dc_wf, 0.025)), 4),
    wf_hi = round(as.numeric(quantile(dc_wf, 0.975)), 4),
    pool_lo = round(as.numeric(quantile(dc_pool, 0.025)), 4),
    pool_hi = round(as.numeric(quantile(dc_pool, 0.975)), 4)
  )
}

# Helper: Conditional fixed-OOF paired bootstrap (B=400)
cond_boot_dc <- function(tm, ev, lp0, lp1, B = 400, seed = 55) {
  set.seed(seed)
  n <- length(tm); ds <- numeric(B)
  for (b in seq_len(B)) {
    ii <- sample.int(n, n, replace = TRUE)
    ds[b] <- cox_cindex(tm[ii], ev[ii], lp1[ii])["c"] - cox_cindex(tm[ii], ev[ii], lp0[ii])["c"]
  }
  ds <- ds[is.finite(ds)]
  c(lo = round(as.numeric(quantile(ds, 0.025)), 4), hi = round(as.numeric(quantile(ds, 0.975)), 4))
}

# Helper: Nested Ridge Cox on EXACT SAME saved 20x5 outer folds (with explicit failure log, NO silent fallback!)
run_cox_nested_ridge_cv <- function(df, raw_tx_df, coh_type, tcol, ecol, feat_cols, fold_mat, seed_base = 61000) {
  n <- nrow(df); R <- ncol(fold_mat); K <- max(fold_mat)
  lp0_mat <- matrix(NA_real_, n, R); lp1_mat <- matrix(NA_real_, n, R)
  wf_c0_rep <- numeric(R); wf_c1_rep <- numeric(R)
  pool_c0_rep <- numeric(R); pool_c1_rep <- numeric(R)
  n_total_folds <- R * K; n_fail <- 0L
  lambdas <- numeric(0); fold_events <- integer(0)

  for (r in seq_len(R)) {
    lp0 <- rep(NA_real_, n); lp1 <- rep(NA_real_, n)
    num0 <- 0; num1 <- 0; den <- 0
    for (k in seq_len(K)) {
      tr_i <- which(fold_mat[, r] != k); te_i <- which(fold_mat[, r] == k)
      ev_tr <- sum(df[[ecol]][tr_i] == 1)
      fold_events <- c(fold_events, ev_tr)
      dtr0 <- data.frame(tm = df[[tcol]][tr_i], ev = df[[ecol]][tr_i], ip = df$IPSSMscore_mean[tr_i])
      f0 <- coxph(Surv(tm, ev) ~ ip, data = dtr0)
      p0 <- as.numeric(predict(f0, newdata = data.frame(ip = df$IPSSMscore_mean[te_i]), type = "lp", reference = "zero"))
      lp0[te_i] <- p0

      # Extract & standardize predictors strictly inside training fold
      X_src <- if (coh_type == "shio") raw_tx_df[, feat_cols, drop = FALSE] else df[, feat_cols, drop = FALSE]
      X_tr <- as.matrix(X_src[tr_i, , drop = FALSE]); X_te <- as.matrix(X_src[te_i, , drop = FALSE])
      mu <- colMeans(X_tr, na.rm = TRUE); sdv <- apply(X_tr, 2, sd, na.rm = TRUE)
      keep <- is.finite(sdv) & sdv > 0
      X_tr <- scale(X_tr[, keep, drop = FALSE], center = mu[keep], scale = sdv[keep])
      X_te <- scale(X_te[, keep, drop = FALSE], center = mu[keep], scale = sdv[keep])
      X_tr[!is.finite(X_tr)] <- 0; X_te[!is.finite(X_te)] <- 0

      M_tr <- cbind(IPSSM = df$IPSSMscore_mean[tr_i], X_tr)
      M_te <- cbind(IPSSM = df$IPSSMscore_mean[te_i], X_te)
      pf <- c(0, rep(1, ncol(X_tr)))
      y_tr <- Surv(df[[tcol]][tr_i], df[[ecol]][tr_i])
      set.seed(seed_base + r * 10 + k)
      fit_cv <- tryCatch(
        cv.glmnet(M_tr, y_tr, family = "cox", alpha = 0, nfolds = min(5, ev_tr), penalty.factor = pf),
        error = function(e) NULL
      )
      if (is.null(fit_cv) || !is.finite(fit_cv$lambda.min)) {
        n_fail <- n_fail + 1L
        lp1[te_i] <- NA_real_
      } else {
        lambdas <- c(lambdas, fit_cv$lambda.min)
        p1 <- as.numeric(predict(fit_cv, newx = M_te, s = "lambda.min", type = "link"))
        lp1[te_i] <- p1
        c0_k <- cox_cindex(df[[tcol]][te_i], df[[ecol]][te_i], p0)
        c1_k <- cox_cindex(df[[tcol]][te_i], df[[ecol]][te_i], p1)
        if (is.finite(c0_k["c"]) && is.finite(c1_k["c"]) && c0_k["pairs"] > 0) {
          num0 <- num0 + c0_k["c"] * c0_k["pairs"]; num1 <- num1 + c1_k["c"] * c1_k["pairs"]; den <- den + c0_k["pairs"]
        }
      }
    }
    lp0_mat[, r] <- lp0; lp1_mat[, r] <- lp1
    wf_c0_rep[r] <- if (den > 0) num0 / den else NA_real_
    wf_c1_rep[r] <- if (den > 0) num1 / den else NA_real_
    pool_c0_rep[r] <- cox_cindex(df[[tcol]], df[[ecol]], lp0)["c"]
    pool_c1_rep[r] <- if (all(is.finite(lp1))) cox_cindex(df[[tcol]], df[[ecol]], lp1)["c"] else NA_real_
  }
  lp0_avg <- rowMeans(lp0_mat, na.rm = TRUE); lp1_avg <- rowMeans(lp1_mat, na.rm = TRUE)
  list(
    fixed_raw_ipssm_C = unname(cox_cindex(df[[tcol]], df[[ecol]], df$IPSSMscore_mean)["c"]),
    wf_c0 = mean(wf_c0_rep, na.rm = TRUE), wf_c1 = mean(wf_c1_rep, na.rm = TRUE),
    wf_dc_rep = wf_c1_rep - wf_c0_rep,
    pool_c0_avg = unname(cox_cindex(df[[tcol]], df[[ecol]], lp0_avg)["c"]),
    pool_c1_avg = unname(cox_cindex(df[[tcol]], df[[ecol]], lp1_avg)["c"]),
    pool_dc_rep = pool_c1_rep - pool_c0_rep,
    n_total_folds = n_total_folds, n_fail = n_fail,
    lambda_med = if (length(lambdas) > 0) signif(median(lambdas), 3) else NA_real_,
    fold_ev_min = min(fold_events), fold_ev_med = median(fold_events),
    lp0_avg = lp0_avg, lp1_avg = lp1_avg
  )
}

oof_rows <- list()
cox_art_rows <- list()
ridge_diag_rows <- list()
saved_lps <- list()

cox_bench_specs <- list(
  list(name = "Shiozawa_PureNonOv_LFS", df = sh_lfs, raw = sh_lfs_raw, type = "shio", tc = "LFS_YEARS", ec = "LFS_STATUS",
       axes = c("DOM_Mature_Myeloid", "DOM_Stem_Progenitor", "DOM_Stem_minus_Myeloid", "DOM_Tcell_Effector_TIS", "TE_LTR_log2", "TE_LINE_log2", "DOM_Aging_Inflam_PC1"),
       core_boot = c("DOM_Mature_Myeloid", "DOM_Stem_Progenitor", "TE_LTR_log2"),
       ridge_cols = sh_tx_cols, ridge_lbl = "Nested_Ridge_65Tx"),
  list(name = "Shiozawa_PureNonOv_OS",  df = sh_os,  raw = sh_os_raw,  type = "shio", tc = "OS_YEARS",  ec = "OS_STATUS",
       axes = c("DOM_Mature_Myeloid", "DOM_Stem_Progenitor", "DOM_Tcell_Effector_TIS", "TE_LTR_log2", "TE_LINE_log2", "DOM_Aging_Inflam_PC1"),
       core_boot = c("DOM_Mature_Myeloid", "TE_LTR_log2", "TE_LINE_log2"),
       ridge_cols = sh_tx_cols, ridge_lbl = "Nested_Ridge_65Tx"),
  list(name = "Gerstung_PureNonOv_LFS", df = ge_lfs, raw = NULL,       type = "gerst", tc = "LFS_YEARS", ec = "LFS_STATUS",
       axes = c("SIG_EMK_Erythroid_Mega", "SIG_IMP_Immature_Stem", "SIG_IMP_minus_EMK", "SIG_IFN_AntigenPres", "SIG_Proliferation_CellCycle", "SIG_LSC17_fixed", "DOM_Karimi_Aging_PC1"),
       core_boot = c("SIG_EMK_Erythroid_Mega", "SIG_IMP_minus_EMK"),
       ridge_cols = c("SIG_EMK_Erythroid_Mega", "SIG_IMP_Immature_Stem", "SIG_Myeloid_GMP", "SIG_Proliferation_CellCycle",
                      "SIG_IFN_AntigenPres", "SIG_Inflam_NFkB_SASP", "SIG_Immune_Checkpoint_Exhaust", "SIG_Hypoxia_Glycolysis",
                      "SIG_OxPhos_Mito", "SIG_DNA_Damage_TP53", "SIG_LSC17_fixed"),
       ridge_lbl = "Nested_Ridge_11Sig"),
  list(name = "Gerstung_PureNonOv_OS",  df = ge_os,  raw = NULL,       type = "gerst", tc = "OS_YEARS",  ec = "OS_STATUS",
       axes = c("SIG_EMK_Erythroid_Mega", "SIG_IMP_minus_EMK", "SIG_IFN_AntigenPres", "SIG_LSC17_fixed", "DOM_Karimi_Aging_PC1"),
       core_boot = c("SIG_EMK_Erythroid_Mega", "SIG_IFN_AntigenPres"),
       ridge_cols = c("SIG_EMK_Erythroid_Mega", "SIG_IMP_Immature_Stem", "SIG_Myeloid_GMP", "SIG_Proliferation_CellCycle",
                      "SIG_IFN_AntigenPres", "SIG_Inflam_NFkB_SASP", "SIG_Immune_Checkpoint_Exhaust", "SIG_Hypoxia_Glycolysis",
                      "SIG_OxPhos_Mito", "SIG_DNA_Damage_TP53", "SIG_LSC17_fixed"),
       ridge_lbl = "Nested_Ridge_11Sig")
)

for (idx_s in seq_along(cox_bench_specs)) {
  sp <- cox_bench_specs[[idx_s]]
  fm <- folds_list[[sp$name]]
  # Run Nested Ridge first so we can compute exact same-fold paired single-axis vs Ridge delta!
  rd <- run_cox_nested_ridge_cv(sp$df, sp$raw, sp$type, sp$tc, sp$ec, sp$ridge_cols, fm, seed_base = 60000 + idx_s * 1000)
  ridge_diag_rows[[length(ridge_diag_rows) + 1]] <- data.frame(
    cohort_endpoint = sp$name, model = sp$ridge_lbl, n = nrow(sp$df), events = sum(sp$df[[sp$ec]] == 1),
    n_predictors = length(sp$ridge_cols), n_outer_folds = rd$n_total_folds, n_glmnet_fail = rd$n_fail,
    fold_train_events_min = rd$fold_ev_min, fold_train_events_med = rd$fold_ev_med,
    lambda_min_median = rd$lambda_med,
    wf_dC_mean = round(mean(rd$wf_dc_rep, na.rm = TRUE), 4),
    wf_dC_median = round(median(rd$wf_dc_rep, na.rm = TRUE), 4),
    wf_dC_IQR = round(IQR(rd$wf_dc_rep, na.rm = TRUE), 4),
    wf_pct_rep_pos = round(100 * mean(rd$wf_dc_rep > 0, na.rm = TRUE), 1),
    pool_dC_avg = round(rd$pool_c1_avg - rd$pool_c0_avg, 4),
    stringsAsFactors = FALSE
  )
  cb_rd <- cond_boot_dc(sp$df[[sp$tc]], sp$df[[sp$ec]], rd$lp0_avg, rd$lp1_avg, B = 400, seed = 700 + idx_s)
  oof_rows[[length(oof_rows) + 1]] <- data.frame(
    cohort_endpoint = sp$name, metric_type = "C-index", model_class = "Nested_Ridge", model_name = sp$ridge_lbl,
    n = nrow(sp$df), events = sum(sp$df[[sp$ec]] == 1), repeats_folds = "20x5",
    fixed_raw_base = round(rd$fixed_raw_ipssm_C, 4),
    wf_base = round(rd$wf_c0, 4), wf_new = round(rd$wf_c1, 4), wf_delta = round(rd$wf_c1 - rd$wf_c0, 4),
    wf_rep_med = round(median(rd$wf_dc_rep, na.rm = TRUE), 4), wf_rep_IQR = round(IQR(rd$wf_dc_rep, na.rm = TRUE), 4),
    wf_pct_rep_pos = round(100 * mean(rd$wf_dc_rep > 0, na.rm = TRUE), 1),
    pool_base = round(rd$pool_c0_avg, 4), pool_new = round(rd$pool_c1_avg, 4), pool_delta = round(rd$pool_c1_avg - rd$pool_c0_avg, 4),
    cond_boot_lo = cb_rd["lo"], cond_boot_hi = cb_rd["hi"],
    idgrp_boot_wf_lo = NA_real_, idgrp_boot_wf_hi = NA_real_,
    idgrp_boot_pool_lo = NA_real_, idgrp_boot_pool_hi = NA_real_,
    paired_vs_ridge_wf_delta = 0.0,
    stringsAsFactors = FALSE
  )

  for (j in seq_along(sp$axes)) {
    ax <- sp$axes[j]
    res <- run_cox_single_cv(sp$df, sp$raw, sp$type, sp$tc, sp$ec, ax, fm)
    cb <- cond_boot_dc(sp$df[[sp$tc]], sp$df[[sp$ec]], res$lp0_avg, res$lp1_avg, B = 400, seed = 800 + idx_s * 50 + j)
    ib <- if (ax %in% sp$core_boot) {
      run_cox_id_grouped_bootstrap(sp$df, sp$raw, sp$type, sp$tc, sp$ec, ax, B = 200, seed = 41000 + idx_s * 500 + j * 10)
    } else list(wf_lo = NA_real_, wf_hi = NA_real_, pool_lo = NA_real_, pool_hi = NA_real_)
    m_cls <- if (ax %in% c("SIG_LSC17_fixed", "DOM_Aging_Inflam_PC1", "DOM_Karimi_Aging_PC1")) "External_Comparator" else "Single_Axis"
    paired_vs_rd <- mean(res$wf_dc_rep - rd$wf_dc_rep, na.rm = TRUE)

    oof_rows[[length(oof_rows) + 1]] <- data.frame(
      cohort_endpoint = sp$name, metric_type = "C-index", model_class = m_cls, model_name = ax,
      n = nrow(sp$df), events = sum(sp$df[[sp$ec]] == 1), repeats_folds = "20x5",
      fixed_raw_base = round(res$fixed_raw_ipssm_C, 4),
      wf_base = round(res$wf_c0, 4), wf_new = round(res$wf_c1, 4), wf_delta = round(res$wf_c1 - res$wf_c0, 4),
      wf_rep_med = round(median(res$wf_dc_rep, na.rm = TRUE), 4), wf_rep_IQR = round(IQR(res$wf_dc_rep, na.rm = TRUE), 4),
      wf_pct_rep_pos = round(100 * mean(res$wf_dc_rep > 0, na.rm = TRUE), 1),
      pool_base = round(res$pool_c0_avg, 4), pool_new = round(res$pool_c1_avg, 4), pool_delta = round(res$pool_c1_avg - res$pool_c0_avg, 4),
      cond_boot_lo = cb["lo"], cond_boot_hi = cb["hi"],
      idgrp_boot_wf_lo = ib$wf_lo, idgrp_boot_wf_hi = ib$wf_hi,
      idgrp_boot_pool_lo = ib$pool_lo, idgrp_boot_pool_hi = ib$pool_hi,
      paired_vs_ridge_wf_delta = round(paired_vs_rd, 4),
      stringsAsFactors = FALSE
    )

    # Save Cox within-fold vs pooled artifact comparison row
    cox_art_rows[[length(cox_art_rows) + 1]] <- data.frame(
      cohort_endpoint = sp$name, model_name = ax, n = nrow(sp$df), events = sum(sp$df[[sp$ec]] == 1),
      fixed_raw_IPSSM_C = round(res$fixed_raw_ipssm_C, 4),
      within_fold_base_C = round(res$wf_c0, 4), pooled_OOF_base_C = round(res$pool_c0_avg, 4),
      base_pool_minus_wf = round(res$pool_c0_avg - res$wf_c0, 4),
      within_fold_new_C = round(res$wf_c1, 4), pooled_OOF_new_C = round(res$pool_c1_avg, 4),
      within_fold_dC = round(res$wf_c1 - res$wf_c0, 4), pooled_OOF_dC = round(res$pool_c1_avg - res$pool_c0_avg, 4),
      dC_pool_minus_wf = round((res$pool_c1_avg - res$pool_c0_avg) - (res$wf_c1 - res$wf_c0), 4),
      stringsAsFactors = FALSE
    )

    # Save LPs for calibration & DCA on key pure-MDS models
    if ((sp$name == "Shiozawa_PureNonOv_LFS" && ax == "DOM_Mature_Myeloid") ||
        (sp$name == "Shiozawa_PureNonOv_OS"  && ax == "TE_LTR_log2") ||
        (sp$name == "Gerstung_PureNonOv_LFS" && ax == "SIG_EMK_Erythroid_Mega")) {
      saved_lps[[paste0(sp$name, "__", ax)]] <- list(df = sp$df, tc = sp$tc, ec = sp$ec, lp0 = res$lp0_avg, lp1 = res$lp1_avg)
    }
  }
}

# --- 3C. TRIAGE Pure MDS 166 Unified Same-Fold 20x5 OOF Benchmark ---
cat("--- 3C. TRIAGE Pure MDS 166 Unified 20x5 Same-Fold OOF Benchmark ---\n")
X0_all <- as.matrix(tr_p[, c("is_RAEB1", mut_cols), drop = FALSE])
p0_tr_mat <- matrix(NA_real_, nrow(tr_p), R_REP)
wf_auc0_tr <- numeric(R_REP)
tr_nfail_base <- 0L
# Fit baseline RAEB1+10Mut Ridge ONCE on shared 20x5 folds
for (r in seq_len(R_REP)) {
  p0 <- numeric(nrow(tr_p)); fa0 <- numeric(K_FOLD)
  for (k in seq_len(K_FOLD)) {
    ti <- fm_tr[, r] != k; te <- fm_tr[, r] == k
    set.seed(90000 + r * 10 + k)
    cv0 <- tryCatch(cv.glmnet(X0_all[ti, , drop = FALSE], y_tr[ti], family = "binomial", alpha = 0, nfolds = 5,
                              penalty.factor = c(0, rep(1, length(mut_cols)))), error = function(e) NULL)
    if (is.null(cv0)) { tr_nfail_base <- tr_nfail_base + 1L; p0[te] <- mean(y_tr[ti]) }
    else p0[te] <- as.numeric(predict(cv0, newx = X0_all[te, , drop = FALSE], s = "lambda.min", type = "response"))
    fa0[k] <- roc_auc(y_tr[te], p0[te])
  }
  p0_tr_mat[, r] <- p0; wf_auc0_tr[r] <- mean(fa0, na.rm = TRUE)
}
p0_tr_avg <- rowMeans(p0_tr_mat)

tr_models <- list(
  list(lbl = "SIG_IMP_Immature_Stem", cols = c("SIG_IMP_Immature_Stem"), cls = "Single_Axis", do_boot = TRUE),
  list(lbl = "SIG_Tcell_Effector_TIS", cols = c("SIG_Tcell_Effector_TIS"), cls = "Single_Axis", do_boot = TRUE),
  list(lbl = "SIG_EMK_Erythroid_Mega", cols = c("SIG_EMK_Erythroid_Mega"), cls = "Single_Axis", do_boot = FALSE),
  list(lbl = "SIG_IMP_minus_EMK", cols = c("SIG_IMP_minus_EMK"), cls = "Single_Axis", do_boot = FALSE),
  list(lbl = "2Axis_IMP_plus_TIS", cols = c("SIG_IMP_Immature_Stem", "SIG_Tcell_Effector_TIS"), cls = "Two_Axis", do_boot = FALSE),
  list(lbl = "SIG_LSC17_fixed", cols = c("SIG_LSC17_fixed"), cls = "External_Comparator", do_boot = FALSE)
)

cond_boot_dauc <- function(y, p0, p1, B = 400, seed = 88) {
  set.seed(seed); n <- length(y); ds <- numeric(B)
  for (b in seq_len(B)) { ii <- sample.int(n, n, replace = TRUE); ds[b] <- roc_auc(y[ii], p1[ii]) - roc_auc(y[ii], p0[ii]) }
  ds <- ds[is.finite(ds)]
  c(lo = round(as.numeric(quantile(ds, 0.025)), 4), hi = round(as.numeric(quantile(ds, 0.975)), 4))
}

# ID-grouped full-pipeline patient bootstrap for TRIAGE core single axes (B=200)
run_triage_id_grouped_bootstrap <- function(tx_col, B = 200, seed = 48000) {
  set.seed(seed); n <- nrow(tr_p)
  da_wf <- numeric(B); da_pool <- numeric(B)
  for (b in seq_len(B)) {
    idx_b <- sample.int(n, n, replace = TRUE)
    yb <- y_tr[idx_b]
    if (sum(yb == 1) < 6) { da_wf[b] <- NA_real_; da_pool[b] <- NA_real_; next }
    uniq_ids <- unique(idx_b)
    u_f <- make_strat_folds(y_tr[uniq_ids], K = 5, seed = seed + b)
    fb <- as.integer(setNames(u_f, as.character(uniq_ids))[as.character(idx_b)])
    X0b <- X0_all[idx_b, , drop = FALSE]; xtb <- tr_p[[tx_col]][idx_b]
    p0b <- numeric(n); p1b <- numeric(n); fa0 <- numeric(5); fa1 <- numeric(5)
    ok_b <- TRUE
    for (k in 1:5) {
      ti <- fb != k; te <- fb == k
      if (sum(yb[ti] == 1) < 4 || sum(yb[te] == 1) < 1 || sum(yb[te] == 0) < 1) { ok_b <- FALSE; break }
      set.seed(seed + b * 10 + k)
      cv0 <- tryCatch(cv.glmnet(X0b[ti, , drop = FALSE], yb[ti], family = "binomial", alpha = 0, nfolds = 5,
                                penalty.factor = c(0, rep(1, length(mut_cols)))), error = function(e) NULL)
      mu <- mean(xtb[ti]); sdv <- sd(xtb[ti]); if (!is.finite(sdv) || sdv == 0) sdv <- 1
      X1_ti <- cbind(X0b[ti, , drop = FALSE], tx = (xtb[ti] - mu) / sdv)
      X1_te <- cbind(X0b[te, , drop = FALSE], tx = (xtb[te] - mu) / sdv)
      cv1 <- tryCatch(cv.glmnet(X1_ti, yb[ti], family = "binomial", alpha = 0, nfolds = 5,
                                penalty.factor = c(0, rep(1, length(mut_cols)), 0)), error = function(e) NULL)
      if (is.null(cv0) || is.null(cv1)) { ok_b <- FALSE; break }
      p0b[te] <- as.numeric(predict(cv0, newx = X0b[te, , drop = FALSE], s = "lambda.min", type = "response"))
      p1b[te] <- as.numeric(predict(cv1, newx = X1_te, s = "lambda.min", type = "response"))
      fa0[k] <- roc_auc(yb[te], p0b[te]); fa1[k] <- roc_auc(yb[te], p1b[te])
    }
    if (ok_b) { da_wf[b] <- mean(fa1 - fa0); da_pool[b] <- roc_auc(yb, p1b) - roc_auc(yb, p0b) }
    else { da_wf[b] <- NA_real_; da_pool[b] <- NA_real_ }
  }
  da_wf <- da_wf[is.finite(da_wf)]; da_pool <- da_pool[is.finite(da_pool)]
  list(wf_lo = round(as.numeric(quantile(da_wf, 0.025)), 4), wf_hi = round(as.numeric(quantile(da_wf, 0.975)), 4),
       pool_lo = round(as.numeric(quantile(da_pool, 0.025)), 4), pool_hi = round(as.numeric(quantile(da_pool, 0.975)), 4))
}

saved_tr_p1 <- list()
for (tm in tr_models) {
  p1_mat <- matrix(NA_real_, nrow(tr_p), R_REP)
  wf_auc1 <- numeric(R_REP)
  for (r in seq_len(R_REP)) {
    p1 <- numeric(nrow(tr_p)); fa1 <- numeric(K_FOLD)
    for (k in seq_len(K_FOLD)) {
      ti <- fm_tr[, r] != k; te <- fm_tr[, r] == k
      Xtx_tr <- as.matrix(tr_p[ti, tm$cols, drop = FALSE])
      Xtx_te <- as.matrix(tr_p[te, tm$cols, drop = FALSE])
      mu <- colMeans(Xtx_tr); sdv <- apply(Xtx_tr, 2, sd); sdv[sdv == 0] <- 1
      X1_tr <- cbind(X0_all[ti, , drop = FALSE], scale(Xtx_tr, center = mu, scale = sdv))
      X1_te <- cbind(X0_all[te, , drop = FALSE], scale(Xtx_te, center = mu, scale = sdv))
      set.seed(95000 + r * 10 + k)
      cv1 <- cv.glmnet(X1_tr, y_tr[ti], family = "binomial", alpha = 0, nfolds = 5,
                       penalty.factor = c(0, rep(1, length(mut_cols)), rep(0, length(tm$cols))))
      p1[te] <- as.numeric(predict(cv1, newx = X1_te, s = "lambda.min", type = "response"))
      fa1[k] <- roc_auc(y_tr[te], p1[te])
    }
    p1_mat[, r] <- p1; wf_auc1[r] <- mean(fa1, na.rm = TRUE)
  }
  p1_avg <- rowMeans(p1_mat)
  if (tm$lbl == "SIG_IMP_Immature_Stem") saved_tr_p1[[tm$lbl]] <- p1_avg
  cb <- cond_boot_dauc(y_tr, p0_tr_avg, p1_avg, B = 400, seed = 99)
  ib <- if (tm$do_boot) run_triage_id_grouped_bootstrap(tm$cols[1], B = 200, seed = 48000 + match(tm$lbl, sapply(tr_models, `[[`, "lbl")) * 500)
        else list(wf_lo = NA_real_, wf_hi = NA_real_, pool_lo = NA_real_, pool_hi = NA_real_)
  oof_rows[[length(oof_rows) + 1]] <- data.frame(
    cohort_endpoint = "TRIAGE_PureMDS_166", metric_type = "AUC", model_class = tm$cls, model_name = tm$lbl,
    n = nrow(tr_p), events = sum(y_tr == 1), repeats_folds = "20x5",
    fixed_raw_base = round(emp_auc_r1, 4),
    wf_base = round(mean(wf_auc0_tr), 4), wf_new = round(mean(wf_auc1), 4), wf_delta = round(mean(wf_auc1 - wf_auc0_tr), 4),
    wf_rep_med = round(median(wf_auc1 - wf_auc0_tr), 4), wf_rep_IQR = round(IQR(wf_auc1 - wf_auc0_tr), 4),
    wf_pct_rep_pos = round(100 * mean((wf_auc1 - wf_auc0_tr) > 0), 1),
    pool_base = round(roc_auc(y_tr, p0_tr_avg), 4), pool_new = round(roc_auc(y_tr, p1_avg), 4),
    pool_delta = round(roc_auc(y_tr, p1_avg) - roc_auc(y_tr, p0_tr_avg), 4),
    cond_boot_lo = cb["lo"], cond_boot_hi = cb["hi"],
    idgrp_boot_wf_lo = ib$wf_lo, idgrp_boot_wf_hi = ib$wf_hi,
    idgrp_boot_pool_lo = ib$pool_lo, idgrp_boot_pool_hi = ib$pool_hi,
    paired_vs_ridge_wf_delta = NA_real_,
    stringsAsFactors = FALSE
  )
}

oof_df <- do.call(rbind, oof_rows)
cox_art_df <- do.call(rbind, cox_art_rows)
ridge_diag_df <- do.call(rbind, ridge_diag_rows)
write.csv(oof_df, file.path(out_dir, "18_unified_oof_single_vs_ridge.csv"), row.names = FALSE)
write.csv(cox_art_df, file.path(out_dir, "17_cox_within_fold_vs_pooled_oof.csv"), row.names = FALSE)
write.csv(ridge_diag_df, file.path(out_dir, "18b_ridge_fold_diagnostics.csv"), row.names = FALSE)
cat("\nUnified OOF Benchmark (20x5, strict in-fold preproc) summary:\n")
print(oof_df[, c("cohort_endpoint", "model_name", "wf_delta", "pool_delta", "idgrp_boot_wf_lo", "idgrp_boot_wf_hi", "wf_pct_rep_pos")])
cat("\nCox Within-Fold vs Pooled OOF Artifact check:\n")
print(cox_art_df[cox_art_df$model_name %in% c("DOM_Mature_Myeloid", "TE_LTR_log2", "SIG_EMK_Erythroid_Mega"),
                 c("cohort_endpoint", "model_name", "fixed_raw_IPSSM_C", "within_fold_base_C", "pooled_OOF_base_C", "within_fold_dC", "pooled_OOF_dC")])

# --- 3D. Matched Random Gene-Set Null Benchmark (B=200, M12) ---
cat("\n--- 3D. Matched Random Gene-Set Null (B=200 on Identical Saved Outer Folds) ---\n")
set.seed(20261225)
rank_ss_score <- function(expr_mat, genes) {
  g <- intersect(genes, rownames(expr_mat))
  if (length(g) < 3) return(rep(NA_real_, ncol(expr_mat)))
  # Mean within-sample rank percentile of genes
  rmat <- apply(expr_mat, 2, rank, ties.method = "average") / nrow(expr_mat)
  colMeans(rmat[g, , drop = FALSE])
}
# Precompute sample rank matrices once for speed!
expr194 <- readRDS(resolve_upstream("data/raw/github/Karimi-Lab__MDS_MOFA/Data/GSE19429_exprs.rds", "MDS_MOFA_KarimiLab/测序数据/GSE19429_exprs.rds"))
if (is.data.frame(expr194)) expr194 <- as.matrix(expr194)
ox_map <- read.csv(file.path(out_dir, "01_oxford_survival_conflict_audit.csv"), stringsAsFactors = FALSE)
ge_gsm194 <- ox_map$GSM_GSE19429_reanalysis[match(ge_lfs$MDS_ID, ox_map$MDS_ID)]
ge_expr_lfs <- expr194[, ge_gsm194, drop = FALSE]
rmat_ge <- apply(ge_expr_lfs, 2, rank, ties.method = "average") / nrow(ge_expr_lfs)
rownames(rmat_ge) <- rownames(ge_expr_lfs)

# Gene expression mean & SD deciles for matched random sampling
g_mu <- rowMeans(ge_expr_lfs, na.rm = TRUE); g_sd <- apply(ge_expr_lfs, 1, sd, na.rm = TRUE)
ok_g <- is.finite(g_mu) & is.finite(g_sd) & g_sd > 0
g_pool <- rownames(ge_expr_lfs)[ok_g]
mu_bin <- cut(g_mu[ok_g], breaks = quantile(g_mu[ok_g], probs = seq(0, 1, 0.2)), include.lowest = TRUE, labels = FALSE)
sd_bin <- cut(g_sd[ok_g], breaks = quantile(g_sd[ok_g], probs = seq(0, 1, 0.2)), include.lowest = TRUE, labels = FALSE)
g_strata <- paste0(mu_bin, "_", sd_bin)
names(g_strata) <- g_pool

emk_genes <- intersect(c("GATA1","KLF1","EPOR","HBB","HBA1","HBA2","GYPA","GYPB","ALAS2","TFR2","ANK1","SPTA1","PF4","PPBP","ITGA2B","GP1BA","VWF","MPL","TAL1","NFE2"), g_pool)
sample_matched_genes <- function(target_genes, strata_vec) {
  t_st <- strata_vec[target_genes]
  picked <- character(0)
  for (st in t_st) {
    cands <- setdiff(names(strata_vec)[strata_vec == st], picked)
    if (length(cands) == 0) cands <- setdiff(names(strata_vec), picked)
    picked <- c(picked, sample(cands, 1))
  }
  picked
}

B_NULL <- 200
fm_gl <- folds_list$Gerstung_PureNonOv_LFS
# Evaluate on first 5 repeats (25 folds) per random set for fast exact null distribution (~5 sec!)
null_ge_wf <- numeric(B_NULL); null_ge_pool <- numeric(B_NULL); null_ge_lrt <- numeric(B_NULL)
for (b in seq_len(B_NULL)) {
  rg <- sample_matched_genes(emk_genes, g_strata)
  sc <- colMeans(rmat_ge[rg, , drop = FALSE])
  # Full sample LRT p
  x_all <- as.numeric(scale(sc))
  f0a <- coxph(Surv(ge_lfs$LFS_YEARS, ge_lfs$LFS_STATUS) ~ ge_lfs$IPSSMscore_mean)
  f1a <- coxph(Surv(ge_lfs$LFS_YEARS, ge_lfs$LFS_STATUS) ~ ge_lfs$IPSSMscore_mean + x_all)
  null_ge_lrt[b] <- as.numeric(anova(f0a, f1a, test = "Chisq")[2, grep("^P", colnames(anova(f0a, f1a, test = "Chisq")))[1]])
  # 5x5 outer folds on identical saved folds
  wf_d <- numeric(5); lp0_m <- matrix(NA_real_, nrow(ge_lfs), 5); lp1_m <- matrix(NA_real_, nrow(ge_lfs), 5)
  for (r in 1:5) {
    n0 <- 0; n1 <- 0; dn <- 0; l0 <- numeric(nrow(ge_lfs)); l1 <- numeric(nrow(ge_lfs))
    for (k in 1:5) {
      ti <- fm_gl[, r] != k; te <- fm_gl[, r] == k
      mu <- mean(sc[ti]); sdv <- sd(sc[ti]); if (sdv == 0) sdv <- 1
      dtr <- data.frame(tm = ge_lfs$LFS_YEARS[ti], ev = ge_lfs$LFS_STATUS[ti], ip = ge_lfs$IPSSMscore_mean[ti], ax = (sc[ti] - mu) / sdv)
      dte <- data.frame(ip = ge_lfs$IPSSMscore_mean[te], ax = (sc[te] - mu) / sdv)
      m0 <- coxph(Surv(tm, ev) ~ ip, data = dtr); m1 <- coxph(Surv(tm, ev) ~ ip + ax, data = dtr)
      p0 <- as.numeric(predict(m0, newdata = dte, type = "lp", reference = "zero"))
      p1 <- as.numeric(predict(m1, newdata = dte, type = "lp", reference = "zero"))
      l0[te] <- p0; l1[te] <- p1
      c0k <- cox_cindex(ge_lfs$LFS_YEARS[te], ge_lfs$LFS_STATUS[te], p0)
      c1k <- cox_cindex(ge_lfs$LFS_YEARS[te], ge_lfs$LFS_STATUS[te], p1)
      if (is.finite(c0k["c"]) && is.finite(c1k["c"]) && c0k["pairs"] > 0) { n0 <- n0 + c0k["c"]*c0k["pairs"]; n1 <- n1 + c1k["c"]*c1k["pairs"]; dn <- dn + c0k["pairs"] }
    }
    wf_d[r] <- (n1 - n0) / dn; lp0_m[, r] <- l0; lp1_m[, r] <- l1
  }
  null_ge_wf[b] <- mean(wf_d)
  null_ge_pool[b] <- cox_cindex(ge_lfs$LFS_YEARS, ge_lfs$LFS_STATUS, rowMeans(lp1_m))["c"] - cox_cindex(ge_lfs$LFS_YEARS, ge_lfs$LFS_STATUS, rowMeans(lp0_m))["c"]
}

obs_ge_emk <- oof_df[oof_df$cohort_endpoint == "Gerstung_PureNonOv_LFS" & oof_df$model_name == "SIG_EMK_Erythroid_Mega", ]
null_df <- data.frame(
  cohort_endpoint = "Gerstung_PureNonOv_LFS",
  reference_axis = "SIG_EMK_Erythroid_Mega",
  n_genes_matched = length(emk_genes),
  B_random_sets = B_NULL,
  obs_wf_dC = obs_ge_emk$wf_delta,
  obs_pool_dC = obs_ge_emk$pool_delta,
  null_wf_dC_mean = round(mean(null_ge_wf), 4),
  null_wf_dC_p95 = round(as.numeric(quantile(null_ge_wf, 0.95)), 4),
  null_wf_dC_max = round(max(null_ge_wf), 4),
  emp_p_obs_vs_random_wf = round(mean(null_ge_wf >= obs_ge_emk$wf_delta), 4),
  null_pool_dC_mean = round(mean(null_ge_pool), 4),
  null_pool_dC_p95 = round(as.numeric(quantile(null_ge_pool, 0.95)), 4),
  emp_p_obs_vs_random_pool = round(mean(null_ge_pool >= obs_ge_emk$pool_delta), 4),
  null_pct_nominal_LRT_p05 = round(100 * mean(null_ge_lrt < 0.05), 1),
  stringsAsFactors = FALSE
)
write.csv(null_df, file.path(out_dir, "19_random_geneset_null.csv"), row.names = FALSE)
print(null_df[, c("reference_axis", "obs_wf_dC", "null_wf_dC_mean", "null_wf_dC_p95", "emp_p_obs_vs_random_wf", "null_pct_nominal_LRT_p05")])

# --- 3E. Calibration (CITL, Calibration Slope 95% CI, Brier) & Shared-Evaluable 11-Threshold DCA (M8) ---
cat("\n--- 3E. OOF Calibration & Shared-Evaluable 11-Threshold DCA ---\n")
# Integer basis-point thresholds: 50..450 step 25 (10%-35% = 100..350 -> EXACTLY 11 thresholds!)
thr_bp_all <- seq(50L, 450L, by = 25L)
thr_bp_11  <- seq(100L, 350L, by = 25L)
stopifnot(length(thr_bp_11) == 11L)

ipcw_weights_surv <- function(time, status, t_hor) {
  sf_c <- survfit(Surv(time, 1 - status) ~ 1)
  get_G <- function(tt) {
    idx <- findInterval(tt, sf_c$time)
    ifelse(idx == 0, 1, sf_c$surv[idx])
  }
  y_bin <- as.integer(time <= t_hor & status == 1)
  G_ev <- pmax(get_G(pmin(time, t_hor)), 0.05)
  w <- ifelse(time <= t_hor & status == 1, 1 / G_ev, ifelse(time > t_hor, 1 / pmax(get_G(t_hor), 0.05), 0))
  list(y = y_bin, w = w, n_at_risk = sum(time >= t_hor), n_ev_by_t = sum(y_bin == 1))
}

# Compute OOF predicted event probability at t_hor from Cox OOF LP using baseline hazard estimated cleanly
lp_to_risk_t <- function(tm, ev, lp, t_hor) {
  # Fit offset Cox to recover exact baseline cumulative hazard H0(t_hor)
  fit_off <- coxph(Surv(tm, ev) ~ offset(lp))
  bh <- basehaz(fit_off, centered = FALSE)
  idx <- findInterval(t_hor, bh$time)
  H0 <- if (idx == 0) 0 else bh$hazard[idx]
  pmin(pmax(1 - exp(-H0 * exp(lp)), 1e-6), 1 - 1e-6)
}

compute_surv_cal_dca <- function(lbl, tm, ev, lp0, lp1, t_hor = 3.0) {
  iw <- ipcw_weights_surv(tm, ev, t_hor)
  p0 <- lp_to_risk_t(tm, ev, lp0, t_hor)
  p1 <- lp_to_risk_t(tm, ev, lp1, t_hor)

  # Calibration slope (Cox regression on OOF LP) + CITL at t_hor (observed KM risk vs mean predicted risk)
  km_t <- survfit(Surv(tm, ev) ~ 1)
  idx_k <- findInterval(t_hor, km_t$time)
  obs_risk <- if (idx_k == 0) 0 else (1 - km_t$surv[idx_k])
  sl0 <- summary(coxph(Surv(tm, ev) ~ lp0))$coefficients[1, c("coef", "se(coef)")]
  sl1 <- summary(coxph(Surv(tm, ev) ~ lp1))$coefficients[1, c("coef", "se(coef)")]
  brier0 <- sum(iw$w * (iw$y - p0)^2) / sum(iw$w)
  brier1 <- sum(iw$w * (iw$y - p1)^2) / sum(iw$w)

  # DCA across integer bp thresholds with min high-risk N>=5 & LOCKED shared evaluable thresholds
  c_rows <- list()
  for (bp in thr_bp_all) {
    pt <- bp / 1000.0
    n_hi0 <- sum(p0 >= pt); n_hi1 <- sum(p1 >= pt)
    # Use KM-based survival net benefit (Vickers 2008) when >=5 patients above threshold
    calc_nb <- function(p_vec) {
      hi <- p_vec >= pt
      if (sum(hi) < 5) return(NA_real_)
      km_hi <- survfit(Surv(tm[hi], ev[hi]) ~ 1)
      ik <- findInterval(t_hor, km_hi$time)
      r_hi <- if (ik == 0) 0 else (1 - km_hi$surv[ik])
      tp <- mean(hi) * r_hi; fp <- mean(hi) * (1 - r_hi)
      tp - fp * (pt / (1 - pt))
    }
    nb0 <- calc_nb(p0); nb1 <- calc_nb(p1)
    nb_all <- obs_risk - (1 - obs_risk) * (pt / (1 - pt))
    both_ok <- is.finite(nb0) && is.finite(nb1)
    c_rows[[length(c_rows) + 1]] <- data.frame(
      cohort_model = lbl, horizon_years = t_hor, thr_bp = bp, threshold = pt,
      n_high_base = n_hi0, n_high_new = n_hi1, both_evaluable = both_ok,
      NB_base = if (both_ok) round(nb0, 5) else NA_real_,
      NB_new  = if (both_ok) round(nb1, 5) else NA_real_,
      delta_NB = if (both_ok) round(nb1 - nb0, 5) else NA_real_,
      NB_all = round(nb_all, 5), stringsAsFactors = FALSE
    )
  }
  cdf <- do.call(rbind, c_rows)
  sub11 <- cdf[cdf$thr_bp %in% thr_bp_11, ]
  stopifnot(nrow(sub11) == 11L)
  ev11 <- sub11[sub11$both_evaluable, ]
  sum_row <- data.frame(
    cohort_model = lbl, horizon = paste0(t_hor, "y"), n = length(tm), events_total = sum(ev == 1),
    n_at_risk_horizon = iw$n_at_risk, obs_risk = round(obs_risk, 4),
    mean_pred_base = round(mean(p0), 4), mean_pred_new = round(mean(p1), 4),
    CITL_obs_minus_pred_base = round(obs_risk - mean(p0), 4),
    CITL_obs_minus_pred_new  = round(obs_risk - mean(p1), 4),
    cal_slope_base = round(sl0[1], 3), cal_slope_base_lo = round(sl0[1] - 1.96 * sl0[2], 3), cal_slope_base_hi = round(sl0[1] + 1.96 * sl0[2], 3),
    cal_slope_new  = round(sl1[1], 3), cal_slope_new_lo  = round(sl1[1] - 1.96 * sl1[2], 3), cal_slope_new_hi  = round(sl1[1] + 1.96 * sl1[2], 3),
    Brier_base = round(brier0, 4), Brier_new = round(brier1, 4), delta_Brier = round(brier1 - brier0, 4),
    n_thr_10_35_total = nrow(sub11), n_thr_10_35_shared_eval = nrow(ev11),
    mean_NB_base = if (nrow(ev11) > 0) round(mean(ev11$NB_base), 4) else NA_real_,
    mean_NB_new  = if (nrow(ev11) > 0) round(mean(ev11$NB_new), 4) else NA_real_,
    mean_delta_NB = if (nrow(ev11) > 0) round(mean(ev11$delta_NB), 4) else NA_real_,
    pct_shared_thr_improved = if (nrow(ev11) > 0) round(100 * mean(ev11$delta_NB > 0), 1) else NA_real_,
    stringsAsFactors = FALSE
  )
  list(curve = cdf, summary = sum_row)
}

compute_bin_cal_dca <- function(lbl, y, p0, p1) {
  obs_risk <- mean(y)
  l0 <- qlogis(pmin(pmax(p0, 1e-6), 1 - 1e-6)); l1 <- qlogis(pmin(pmax(p1, 1e-6), 1 - 1e-6))
  s0 <- summary(glm(y ~ l0, family = binomial()))$coefficients[2, c("Estimate", "Std. Error")]
  s1 <- summary(glm(y ~ l1, family = binomial()))$coefficients[2, c("Estimate", "Std. Error")]
  b0 <- mean((y - p0)^2); b1 <- mean((y - p1)^2)
  c_rows <- list()
  for (bp in thr_bp_all) {
    pt <- bp / 1000.0
    n_hi0 <- sum(p0 >= pt); n_hi1 <- sum(p1 >= pt)
    calc_nb <- function(pv) {
      hi <- pv >= pt
      if (sum(hi) < 5) return(NA_real_)
      mean(y == 1 & hi) - mean(y == 0 & hi) * (pt / (1 - pt))
    }
    nb0 <- calc_nb(p0); nb1 <- calc_nb(p1)
    nb_all <- obs_risk - (1 - obs_risk) * (pt / (1 - pt))
    both_ok <- is.finite(nb0) && is.finite(nb1)
    c_rows[[length(c_rows) + 1]] <- data.frame(
      cohort_model = lbl, horizon_years = 2.0, thr_bp = bp, threshold = pt,
      n_high_base = n_hi0, n_high_new = n_hi1, both_evaluable = both_ok,
      NB_base = if (both_ok) round(nb0, 5) else NA_real_,
      NB_new  = if (both_ok) round(nb1, 5) else NA_real_,
      delta_NB = if (both_ok) round(nb1 - nb0, 5) else NA_real_,
      NB_all = round(nb_all, 5), stringsAsFactors = FALSE
    )
  }
  cdf <- do.call(rbind, c_rows)
  sub11 <- cdf[cdf$thr_bp %in% thr_bp_11, ]
  stopifnot(nrow(sub11) == 11L)
  ev11 <- sub11[sub11$both_evaluable, ]
  sum_row <- data.frame(
    cohort_model = lbl, horizon = "Binary_MDSp", n = length(y), events_total = sum(y == 1),
    n_at_risk_horizon = length(y), obs_risk = round(obs_risk, 4),
    mean_pred_base = round(mean(p0), 4), mean_pred_new = round(mean(p1), 4),
    CITL_obs_minus_pred_base = round(obs_risk - mean(p0), 4),
    CITL_obs_minus_pred_new  = round(obs_risk - mean(p1), 4),
    cal_slope_base = round(s0[1], 3), cal_slope_base_lo = round(s0[1] - 1.96 * s0[2], 3), cal_slope_base_hi = round(s0[1] + 1.96 * s0[2], 3),
    cal_slope_new  = round(s1[1], 3), cal_slope_new_lo  = round(s1[1] - 1.96 * s1[2], 3), cal_slope_new_hi  = round(s1[1] + 1.96 * s1[2], 3),
    Brier_base = round(b0, 4), Brier_new = round(b1, 4), delta_Brier = round(b1 - b0, 4),
    n_thr_10_35_total = nrow(sub11), n_thr_10_35_shared_eval = nrow(ev11),
    mean_NB_base = if (nrow(ev11) > 0) round(mean(ev11$NB_base), 4) else NA_real_,
    mean_NB_new  = if (nrow(ev11) > 0) round(mean(ev11$NB_new), 4) else NA_real_,
    mean_delta_NB = if (nrow(ev11) > 0) round(mean(ev11$delta_NB), 4) else NA_real_,
    pct_shared_thr_improved = if (nrow(ev11) > 0) round(100 * mean(ev11$delta_NB > 0), 1) else NA_real_,
    stringsAsFactors = FALSE
  )
  list(curve = cdf, summary = sum_row)
}

dca_res_list <- list(
  compute_surv_cal_dca("Shiozawa Pure LFS (3y): IPSS-M + Mature_Myeloid",
                       saved_lps$Shiozawa_PureNonOv_LFS__DOM_Mature_Myeloid$df$LFS_YEARS,
                       saved_lps$Shiozawa_PureNonOv_LFS__DOM_Mature_Myeloid$df$LFS_STATUS,
                       saved_lps$Shiozawa_PureNonOv_LFS__DOM_Mature_Myeloid$lp0,
                       saved_lps$Shiozawa_PureNonOv_LFS__DOM_Mature_Myeloid$lp1, t_hor = 3.0),
  compute_surv_cal_dca("Shiozawa Pure OS (3y): IPSS-M + TE_LTR",
                       saved_lps$Shiozawa_PureNonOv_OS__TE_LTR_log2$df$OS_YEARS,
                       saved_lps$Shiozawa_PureNonOv_OS__TE_LTR_log2$df$OS_STATUS,
                       saved_lps$Shiozawa_PureNonOv_OS__TE_LTR_log2$lp0,
                       saved_lps$Shiozawa_PureNonOv_OS__TE_LTR_log2$lp1, t_hor = 3.0),
  compute_surv_cal_dca("Gerstung Pure LFS (3y): IPSS-M + EMK",
                       saved_lps$Gerstung_PureNonOv_LFS__SIG_EMK_Erythroid_Mega$df$LFS_YEARS,
                       saved_lps$Gerstung_PureNonOv_LFS__SIG_EMK_Erythroid_Mega$df$LFS_STATUS,
                       saved_lps$Gerstung_PureNonOv_LFS__SIG_EMK_Erythroid_Mega$lp0,
                       saved_lps$Gerstung_PureNonOv_LFS__SIG_EMK_Erythroid_Mega$lp1, t_hor = 3.0),
  compute_bin_cal_dca("TRIAGE Pure MDS (166): Fair Base + IMP_Stem", y_tr, p0_tr_avg, saved_tr_p1$SIG_IMP_Immature_Stem)
)
dca_sum_df <- do.call(rbind, lapply(dca_res_list, `[[`, "summary"))
dca_crv_df <- do.call(rbind, lapply(dca_res_list, `[[`, "curve"))
write.csv(dca_sum_df, file.path(out_dir, "20_oof_calibration_and_11thr_dca.csv"), row.names = FALSE)
write.csv(dca_crv_df, file.path(out_dir, "20b_dca_curves_v2.csv"), row.names = FALSE)
print(dca_sum_df[, c("cohort_model", "n_at_risk_horizon", "cal_slope_new", "delta_Brier", "n_thr_10_35_shared_eval", "mean_delta_NB", "pct_shared_thr_improved")])

# --- 3F. Riley et al. External Validation Sample-Size Illustration (m1) ---
# Exact Riley et al. (Stat Med 2021) analytical precision formula for O/E ratio (SE(ln OE) <= 0.10)
# and C-index precision (SE(C) <= 0.025, Newcombe/Hanley-McNeil approximation) across realistic MDS 3-year event rates
riley_rows <- list()
for (p_ev in c(0.20, 0.25, 0.30)) {
  for (c_target in c(0.75, 0.80)) {
    # 1. Precision of O/E ratio: SE(ln(O/E)) = sqrt((1 - p_ev) / (N * p_ev)) <= 0.10 (approx 95% CI width ~0.40)
    n_oe <- ceiling((1 - p_ev) / (p_ev * 0.10^2))
    # 2. Precision of C-index: Hanley-McNeil variance for SE(C) <= 0.025 (95% CI width ~0.10)
    Q1 <- c_target / (2 - c_target); Q2 <- 2 * c_target^2 / (1 + c_target)
    # Var(C) = [C(1-C) + (n1-1)(Q1-C^2) + (n0-1)(Q2-C^2)] / (n1*n0)
    # Solve numerically for N with n1 = N*p_ev, n0 = N*(1-p_ev)
    n_c <- NA_integer_
    for (nn in seq(100, 3000, by = 5)) {
      n1 <- nn * p_ev; n0 <- nn * (1 - p_ev)
      vc <- (c_target * (1 - c_target) + (n1 - 1) * (Q1 - c_target^2) + (n0 - 1) * (Q2 - c_target^2)) / (n1 * n0)
      if (sqrt(vc) <= 0.025) { n_c <- as.integer(nn); break }
    }
    n_req <- max(n_oe, n_c)
    riley_rows[[length(riley_rows) + 1]] <- data.frame(
      assumed_3y_event_rate = p_ev, assumed_C_index = c_target,
      N_for_OE_SE_0.10 = n_oe, N_for_C_SE_0.025 = n_c,
      N_required_max = n_req, expected_events = round(n_req * p_ev),
      stringsAsFactors = FALSE
    )
  }
}
riley_df <- do.call(rbind, riley_rows)
write.csv(riley_df, file.path(out_dir, "21_sample_size_riley_illustration.csv"), row.names = FALSE)
cat("\nRiley et al. illustrative external-validation sample sizes (SE(ln OE)<=0.10, SE(C)<=0.025):\n")
print(riley_df)

# Save full R sessionInfo() snapshot (m5)
capture.output(sessionInfo(), file = file.path(out_dir, "22_r_session_info.txt"))
cat("\n[DONE] Script 27 completed cleanly!\n")
