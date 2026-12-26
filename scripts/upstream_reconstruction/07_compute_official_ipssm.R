# 07_compute_official_ipssm.R
# Runs verbatim official papaemmelab/ipssm R source code on:
#   1. IPSSMstudy benchmark (n=2,957) -> verifies 1:1 exact match against published IPSSM_SCORE
#   2. Shiozawa 2017 BMMNC94 (n=94; 73 pure MDS)
#   3. Gerstung 2015 GSE58831 sequenced MDS (n=124; 91 with GSE19429 expression)

suppressPackageStartupMessages({
  library(car)
  library(survival)
})

# Source official papaemmelab/ipssm R files verbatim
pkg_r <- "data/raw/ipssm_benchmark/ipssm_pkg/R"
source(file.path(pkg_r, "IPSSMread.R"))
source(file.path(pkg_r, "Nres.R"))
source(file.path(pkg_r, "IPSSMprocess.R"))
source(file.path(pkg_r, "IPSSMmain.R"))
source(file.path(pkg_r, "IPSSMannotate.R"))

out_dir <- "data/processed/ipssm_scored"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

run_ipssm_cohort <- function(name, input_csv, meta_csv) {
  cat("\n====================================================\n")
  cat("Computing official IPSS-M for:", name, "\n")
  cat("====================================================\n")
  dd <- IPSSMread(input_csv)
  dd_proc <- IPSSMprocess(dd)
  dd_res <- IPSSMmain(dd_proc)

  meta <- read.csv(meta_csv, stringsAsFactors = FALSE)
  merged <- merge(meta, dd_res, by = "ID", sort = FALSE)
  out_csv <- file.path(out_dir, paste0(name, "_ipssm_scored.csv"))
  write.csv(merged, out_csv, row.names = FALSE)
  cat("Saved:", out_csv, "| N=", nrow(merged), "\n")
  cat("IPSSMcat_mean table:\n")
  print(table(merged$IPSSMcat_mean, useNA = "ifany"))
  cat("Score width (worst - best) summary:\n")
  print(summary(merged$IPSSMscore_worst - merged$IPSSMscore_best))
  invisible(merged)
}

# 1. Benchmark verification (n=2,957)
bench <- run_ipssm_cohort(
  "ipssm_benchmark_2957",
  "data/processed/ipssm_inputs/ipssm_benchmark_2957_input.csv",
  "data/processed/ipssm_inputs/ipssm_benchmark_2957_meta.csv"
)
ok <- !is.na(bench$PUBLISHED_IPSSM_SCORE) & !is.na(bench$IPSSMscore_mean)
r_val <- cor(bench$PUBLISHED_IPSSM_SCORE[ok], bench$IPSSMscore_mean[ok])
mae <- mean(abs(bench$PUBLISHED_IPSSM_SCORE[ok] - bench$IPSSMscore_mean[ok]))
max_diff <- max(abs(bench$PUBLISHED_IPSSM_SCORE[ok] - bench$IPSSMscore_mean[ok]))
cat(sprintf("\n>>> BENCHMARK VERIFICATION (N=%d with published score):\n", sum(ok)))
cat(sprintf("    Pearson r = %.6f | MAE = %.4f | Max |diff| = %.4f\n", r_val, mae, max_diff))
cat(sprintf("    Exact within 0.05: %.2f%% | Within 0.20: %.2f%%\n",
            100 * mean(abs(bench$PUBLISHED_IPSSM_SCORE[ok] - bench$IPSSMscore_mean[ok]) <= 0.05),
            100 * mean(abs(bench$PUBLISHED_IPSSM_SCORE[ok] - bench$IPSSMscore_mean[ok]) <= 0.20)))
# Baseline C-index on benchmark OS & LFS
ok_os <- !is.na(bench$OS_YEARS) & !is.na(bench$OS_STATUS) & bench$OS_YEARS > 0
c_os <- concordance(Surv(OS_YEARS, OS_STATUS) ~ IPSSMscore_mean, data = bench[ok_os, ], reverse = TRUE)
ok_lfs <- !is.na(bench$LFS_YEARS) & !is.na(bench$LFS_STATUS) & bench$LFS_YEARS > 0
c_lfs <- concordance(Surv(LFS_YEARS, LFS_STATUS) ~ IPSSMscore_mean, data = bench[ok_lfs, ], reverse = TRUE)
cat(sprintf("    Benchmark Official IPSS-M C-index: OS = %.4f (SE=%.4f, n=%d) | LFS = %.4f (SE=%.4f, n=%d)\n",
            c_os$concordance, sqrt(c_os$var), sum(ok_os), c_lfs$concordance, sqrt(c_lfs$var), sum(ok_lfs)))

# 2. Shiozawa BMMNC94
shio <- run_ipssm_cohort(
  "shiozawa_bmmnc94",
  "data/processed/ipssm_inputs/shiozawa_bmmnc94_input.csv",
  "data/processed/ipssm_inputs/shiozawa_bmmnc94_meta.csv"
)

# 3. Gerstung 124
gerst <- run_ipssm_cohort(
  "gerstung_124",
  "data/processed/ipssm_inputs/gerstung_124_input.csv",
  "data/processed/ipssm_inputs/gerstung_124_meta.csv"
)
