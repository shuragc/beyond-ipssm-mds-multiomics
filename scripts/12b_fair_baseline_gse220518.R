# 12b_fair_baseline_gse220518.R
# Audits individual 10-gene mutation associations with MDSp in GSE220518 (n=169, 30 MDSp)
# and evaluates strictly fair baselines:
#   - Baseline A: is_RAEB1 alone (exact binary clinical blast proxy -> non-degenerate OOF AUC!)
#   - Baseline B: is_RAEB1 + Ridge-penalized 10-gene mutation panel (inner-CV glmnet)
#   - Tests single external axes & 2-axis biological composite (SIG_IMP_Immature_Stem + SIG_Tcell_Effector_TIS)

suppressPackageStartupMessages({
  library(glmnet)
})

set.seed(20261210)
res_dir <- "results/triage_gse220518_validation"
d <- read.csv(file.path(res_dir, "gse220518_169_multimodal.csv"), stringsAsFactors = FALSE)

roc_auc <- function(y, score) {
  pos <- score[y == 1]; neg <- score[y == 0]
  r <- rank(c(pos, neg), ties.method = "average")
  (sum(r[seq_along(pos)]) - length(pos) * (length(pos) + 1) / 2) / (length(pos) * length(neg))
}

bin_nri_idi <- function(y, p0, p1) {
  ev <- y == 1; ne <- y == 0
  dp <- p1 - p0
  c(cNRI = (mean(dp[ev] > 1e-8) - mean(dp[ev] < -1e-8)) + (mean(dp[ne] < -1e-8) - mean(dp[ne] > 1e-8)),
    IDI = mean(dp[ev]) - mean(dp[ne]))
}

make_strat_folds <- function(y, K = 5, seed = 1) {
  set.seed(seed)
  f <- integer(length(y))
  for (lv in unique(y)) {
    idx <- sample(which(y == lv))
    f[idx] <- rep(seq_len(K), length.out = length(idx))
  }
  f
}

boot_dauc <- function(y, s0, s1, B = 500, seed = 42) {
  set.seed(seed)
  n <- length(y); ds <- numeric(B)
  for (b in seq_len(B)) {
    ii <- sample.int(n, n, replace = TRUE)
    ds[b] <- roc_auc(y[ii], s1[ii]) - roc_auc(y[ii], s0[ii])
  }
  ds <- ds[is.finite(ds)]
  ci <- quantile(ds, c(0.025, 0.975), na.rm = TRUE)
  p <- 2 * min(mean(ds <= 0), mean(ds >= 0))
  c(ci_lo = as.numeric(ci[1]), ci_hi = as.numeric(ci[2]), p_boot = p)
}

# 1. Inspect each of the 10 mutations vs MDSp
mut_cols <- paste0("m_", c("SF3B1", "SRSF2", "U2AF1", "TET2", "DNMT3A", "ASXL1", "RUNX1", "IDH1", "IDH2", "EZH2"))
cat("=== 1. Individual Mutation & RAEB-1 Univariate Associations with MDSp (n=169, 30 MDSp) ===\n")
for (mc in c("is_RAEB1", mut_cols)) {
  tab <- table(d[[mc]], d$y_prog)
  n1 <- sum(d[[mc]] == 1)
  ev1 <- sum(d[[mc]] == 1 & d$y_prog == 1)
  ft <- fisher.test(tab)
  cat(sprintf("  %-10s: mut=%3d (MDSp=%2d, %.1f%%) | OR=%.2f, Fisher p=%.4f\n",
              mc, n1, ev1, if (n1 > 0) 100 * ev1 / n1 else 0, ft$estimate, ft$p.value))
}

# 2. Fair Baseline Evaluation (20x5 stratified CV):
#    Baseline A: is_RAEB1 only (or is_RAEB1 + SF3B1 + RUNX1 + ASXL1 + U2AF1 + SRSF2 Ridge)
eval_fair <- function(tx_vars, label, use_mut_ridge = TRUE, R = 20, K = 5) {
  n <- nrow(d)
  y <- d$y_prog
  X_base_cols <- if (use_mut_ridge) c("is_RAEB1", mut_cols) else c("is_RAEB1")

  # Full-sample LRT (vs is_RAEB1 + top mutated genes or is_RAEB1)
  f0 <- glm(as.formula(paste("y_prog ~", paste(X_base_cols, collapse = " + "))), data = d, family = binomial())
  d_std <- d
  for (tv in tx_vars) d_std[[tv]] <- as.numeric(scale(d_std[[tv]]))
  f1 <- glm(as.formula(paste("y_prog ~", paste(c(X_base_cols, tx_vars), collapse = " + "))), data = d_std, family = binomial())
  lrt_p <- as.numeric(anova(f0, f1, test = "Chisq")[2, "Pr(>Chi)"])

  p0_mat <- matrix(NA_real_, n, R); p1_mat <- matrix(NA_real_, n, R)
  for (r in seq_len(R)) {
    folds <- make_strat_folds(y, K = K, seed = 3000 + r)
    p0 <- numeric(n); p1 <- numeric(n)
    for (k in seq_len(K)) {
      tr <- folds != k; te <- folds == k
      if (!use_mut_ridge) {
        # Simple unpenalized logistic: is_RAEB1 vs is_RAEB1 + tx
        dtr <- d[tr, ]; dte <- d[te, ]
        for (tv in tx_vars) {
          mu <- mean(dtr[[tv]]); sdv <- sd(dtr[[tv]]); if (sdv == 0) sdv <- 1
          dtr[[tv]] <- (dtr[[tv]] - mu) / sdv; dte[[tv]] <- (dte[[tv]] - mu) / sdv
        }
        m0 <- glm(y_prog ~ is_RAEB1, data = dtr, family = binomial())
        m1 <- glm(as.formula(paste("y_prog ~ is_RAEB1 +", paste(tx_vars, collapse = " + "))), data = dtr, family = binomial())
        p0[te] <- predict(m0, newdata = dte, type = "response")
        p1[te] <- predict(m1, newdata = dte, type = "response")
      } else {
        # Ridge logistic on is_RAEB1 + 10 mutations (fair non-overfitted genetic baseline!)
        X0_tr <- as.matrix(d[tr, X_base_cols, drop = FALSE])
        X0_te <- as.matrix(d[te, X_base_cols, drop = FALSE])
        set.seed(9000 + r * 10 + k)
        cv0 <- cv.glmnet(X0_tr, y[tr], family = "binomial", alpha = 0, nfolds = 5, penalty.factor = c(0, rep(1, length(mut_cols))))
        p0[te] <- as.numeric(predict(cv0, newx = X0_te, s = "lambda.min", type = "response"))

        Xtx_tr <- as.matrix(d[tr, tx_vars, drop = FALSE])
        Xtx_te <- as.matrix(d[te, tx_vars, drop = FALSE])
        mu <- colMeans(Xtx_tr); sdv <- apply(Xtx_tr, 2, sd); sdv[sdv == 0] <- 1
        Xtx_tr <- scale(Xtx_tr, center = mu, scale = sdv)
        Xtx_te <- scale(Xtx_te, center = mu, scale = sdv)
        X1_tr <- cbind(X0_tr, Xtx_tr); X1_te <- cbind(X0_te, Xtx_te)
        set.seed(9500 + r * 10 + k)
        cv1 <- cv.glmnet(X1_tr, y[tr], family = "binomial", alpha = 0, nfolds = 5,
                         penalty.factor = c(0, rep(1, length(mut_cols)), rep(0, length(tx_vars))))
        p1[te] <- as.numeric(predict(cv1, newx = X1_te, s = "lambda.min", type = "response"))
      }
    }
    p0_mat[, r] <- p0; p1_mat[, r] <- p1
  }
  p0_avg <- rowMeans(p0_mat); p1_avg <- rowMeans(p1_mat)
  auc0 <- roc_auc(y, p0_avg); auc1 <- roc_auc(y, p1_avg)
  bt <- boot_dauc(y, p0_avg, p1_avg, B = 500, seed = 88)
  ni <- bin_nri_idi(y, p0_avg, p1_avg)
  data.frame(
    baseline = if (use_mut_ridge) "RAEB1+10Mut_Ridge" else "RAEB1_only",
    addon = label, n = n, events = sum(y == 1),
    LRT_p = signif(lrt_p, 3),
    AUC_oof_base = round(auc0, 4), AUC_oof_new = round(auc1, 4),
    dAUC_oof = round(auc1 - auc0, 4),
    dAUC_ci_lo = round(bt["ci_lo"], 4), dAUC_ci_hi = round(bt["ci_hi"], 4),
    dAUC_boot_p = signif(bt["p_boot"], 3),
    cNRI = round(ni["cNRI"], 3), IDI = round(ni["IDI"], 4),
    stringsAsFactors = FALSE
  )
}

cat("\n=== 2. Fair-Baseline OOF Validation in GSE220518 (n=169, 30 MDSp) ===\n")
tests <- list(
  list(v = c("SIG_Tcell_Effector_TIS"), lbl = "+ Tcell_Effector_TIS"),
  list(v = c("SIG_Immune_Checkpoint_Exhaust"), lbl = "+ Immune_Checkpoint_Exhaust"),
  list(v = c("SIG_IMP_Immature_Stem"), lbl = "+ IMP_Immature_Stem"),
  list(v = c("SIG_EMK_Erythroid_Mega"), lbl = "+ EMK_Erythroid_Mega"),
  list(v = c("SIG_IMP_minus_EMK"), lbl = "+ IMP_minus_EMK"),
  list(v = c("SIG_LSC17_fixed"), lbl = "+ LSC17_fixed"),
  list(v = c("SIG_IMP_Immature_Stem", "SIG_Tcell_Effector_TIS"), lbl = "+ 2-Axis (IMP + Tcell_TIS)")
)

rows_a <- do.call(rbind, lapply(tests, function(x) eval_fair(x$v, x$lbl, use_mut_ridge = FALSE, R = 20)))
rows_b <- do.call(rbind, lapply(tests, function(x) eval_fair(x$v, x$lbl, use_mut_ridge = TRUE, R = 10)))
out_fair <- rbind(rows_a, rows_b)
print(out_fair)
write.csv(out_fair, file.path(res_dir, "gse220518_169_fair_baseline_validation.csv"), row.names = FALSE)
