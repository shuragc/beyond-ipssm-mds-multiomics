# Upstream Public Data Retrieval & Preprocessing Reconstruction Pipeline

This directory contains the clean, zero-patient-ID upstream retrieval and preprocessing scripts required to reconstruct all 16 intermediate tables under `data/processed/` and `results/triage_gse220518_validation/` directly from original third-party public repositories prior to running the v2/R3/R4 audit and benchmarking scripts (`scripts/25_v2_*` through `scripts/31_v2_*`).

No third-party patient-level clinical or genomic matrices are distributed in this GitHub repository (`D4 A+` data governance).

## Execution Order (Run from Repository Root)

```powershell
# Stage 1: Download public schemas, GEO metadata, GitHub companion repos, & PMC supplements into data/raw/
python scripts/upstream_reconstruction/01_fetch_ipssm_schema_and_benchmark.py
python scripts/upstream_reconstruction/02_fetch_geo_github_cohorts.py
python scripts/upstream_reconstruction/03b_fetch_pmc_supplements_and_karimi.py
python scripts/upstream_reconstruction/03c_extract_gerstung_and_fetch_epmc_zips.py

# Stage 2: Export companion .Rda objects, verify codings (using bundled 04_run_ipssm_completeness_audit.py helper), prepare 41-variable IPSS-M inputs, & run official papaemmelab/ipssm
Rscript scripts/upstream_reconstruction/04a_export_rda_to_csv.R
python scripts/upstream_reconstruction/05_prep_expression_and_verify_codings.py
python scripts/upstream_reconstruction/06_prepare_ipssm_inputs.py
Rscript scripts/upstream_reconstruction/07_compute_official_ipssm.R
Rscript scripts/upstream_reconstruction/08_extract_transcriptome_features.R
Rscript scripts/upstream_reconstruction/08b_build_gse19429_183_overlap_flag.R

# Stage 3: Download & process TRIAGE-MDS (GSE220518) and Pellagatti CD34+ (GSE114922 TPM + Count_table.txt.gz) matrices
python scripts/upstream_reconstruction/11b_extract_triage_and_download_geo_matrices.py
python scripts/upstream_reconstruction/11c_stream_gse114922_tpm_and_extract_gse220518.py
Rscript scripts/upstream_reconstruction/12_validate_triage_gse220518.R
Rscript scripts/upstream_reconstruction/13_prep_gse114922_and_ingest_pmc.R
```

## Exact Mapping of Reconstructed Local Intermediate Files Consumed by `scripts/25`–`27e`

| Local Intermediate File (Excluded from Git) | Reconstructed By |
| :--- | :--- |
| `data/processed/audit_tables/shiozawa_bmmnc94_{clinical,genotype,transcriptome_scores}.csv` | `04a_export_rda_to_csv.R` |
| `data/processed/audit_tables/gse19429_survival.csv` | `04a_export_rda_to_csv.R` |
| `data/processed/ipssm_inputs/{ipssm_benchmark_2957,shiozawa_bmmnc94,gerstung_124}_{input,meta}.csv` | `06_prepare_ipssm_inputs.py` |
| `data/processed/ipssm_scored/{ipssm_benchmark_2957,shiozawa_bmmnc94,gerstung_124}_ipssm_scored.csv` | `07_compute_official_ipssm.R` |
| `data/processed/modeling/{shiozawa_bmmnc94,gerstung_gse19429_91}_multimodal.csv` | `08_extract_transcriptome_features.R` |
| `data/processed/modeling/gse19429_183_with_overlap_flag.csv` | `08b_build_gse19429_183_overlap_flag.R` |
| `results/triage_gse220518_validation/gse220518_169_multimodal.csv` | `12_validate_triage_gse220518.R` |
| `data/processed/modeling/gse114922_cd34_90_transcriptome_ready.csv` | `13_prep_gse114922_and_ingest_pmc.R` |

## Additional User-Supplied Public File for `scripts/25`

- Place the extracted 82-patient `Table S1` CSV from Pellagatti et al. (*Blood* 2018, `blood843771-suppl1.pdf`, p. 7) at `data/raw/geo/GSE114922_Table_S1_CD34_clinical.csv` (or `$OMICS_DATA_REPOS/GSE114922/Table_S1_CD34_clinical.csv`). All other inputs (`IPSSMstudy`, `GSE58831`/`GSE19429`/`GSE220518` metadata, `MOESM123`, `GSE220518/count_MDS.txt`, `GSE114922_TPM_table.txt.gz`, and `GSE114922_Count_table.txt.gz`) are automatically resolved from `data/raw/` populated by Stages 1–3 above (with automatic fallback to `$OMICS_DATA_REPOS`).
