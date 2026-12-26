# Auditing Public MDS Transcriptomic Resources Against Official 41-Variable IPSS-M

Reproducible Python and R pipeline (`v1.1.3`) for the 41-variable official IPSS-M (`papaemmelab/ipssm`) field completeness audit, missing-predictor component ablation, cross-cohort overlap and Oxford survival provenance audit, GEO compartment record verification, and unified pure-MDS same-fold out-of-fold (OOF) transcriptomic benchmarking.

---

## Authors & Metadata

- **Authors:** Yang Li, Chao Guo\* (ORCID: [0000-0003-3729-4594](https://orcid.org/0000-0003-3729-4594)), Ya-yue Gao (ORCID: [0000-0002-1065-6391](https://orcid.org/0000-0002-1065-6391)), Zhen-ling Li (ORCID: [0000-0002-6623-1683](https://orcid.org/0000-0002-6623-1683))
- **Affiliation:** Department of Hematology, China-Japan Friendship Hospital, Beijing, China
- **Corresponding Author:** Chao Guo ([guochao@cjfh.org.cn](mailto:guochao@cjfh.org.cn))
- **Funding:** Not applicable.
- **Conflict of Interest:** No conflict of interest was reported.
- **Code Repository:** https://github.com/shuragc/beyond-ipssm-mds-multiomics (Clean Single-Commit Release `v1.1.3`)

---

## Release Governance & v1.1.3 Erratum (`D4 A+`)

To respect third-party clinical data redistribution boundaries and minimize cross-database re-identification risk, **`v1.1.3` enforces a strict public whitelist on a single-commit orphan history** (0 parent commits; verified automatically by `scripts/31_v2_d4_whitelist_audit.py`):

1. **Zero patient-level clinical/genomic matrices, zero case-level rows, and zero individual case identifiers** exist in the current `main` branch, its reachable Git history (`0` parent commits), or Release `v1.1.3` (all `data/processed/`, cross-linked `ipssm_matched_id` tables, patient-level OOF prediction rows, embedded clinical table literals, and case-level outlier/focal-deletion rows have been excluded or aggregated to mechanism/gene-frequency summaries).
2. **Self-Contained Upstream Reconstruction Provided (`scripts/upstream_reconstruction/`):** All 15 zero-patient-ID upstream public data retrieval and preprocessing scripts (`01`–`13`, including `04_run_ipssm_completeness_audit.py` and `08b_build_gse19429_183_overlap_flag.R`, plus automated `GSE114922_Count_table.txt.gz` download and standard `data/raw/` resolution in `scripts/25`–`26`) are included so external users can rebuild every intermediate file locally directly from the original public repositories before executing `scripts/25`–`31`.
3. **Legacy `v1.0.0` Deprecation & Methodological Erratum:**
   - Legacy `v1.0.0` contained intermediate patient-level CSV files under `data/processed/` and reported an uncalibrated Wilcoxon tail floor (`<1e-50`) for the `GSE220518` vs `GSE114922` compartment comparison; `v1.1.3` removes all third-party patient-level tables from reachable GitHub history, replaces the compartment test with uniform CPM-vs-CPM rank-sum tests using numerically stable asymptotic normal tails (`2 * pnorm(-abs(z))`, e.g., pure-MDS `CD8A` shift `+34.1 pp`, `r = +0.999`, asymptotic `p = 2.67e-37`), and adopts unified single-source pure-MDS same-fold OOF evaluation (`scripts/27e_v2_r4_unified_oof_and_fg.R`) with strictly training-fold baseline hazards `H0_train(t)` for calibration and decision curve analysis.
   - Legacy GitHub Releases `v1.0.0`–`v1.1.1` have been superseded and removed so only clean single-commit `v1.1.3` remains publicly released; verification logs are recorded in [`docs/D4_PUBLIC_RELEASE_VERIFICATION_LOG.md`](docs/D4_PUBLIC_RELEASE_VERIFICATION_LOG.md) and [`docs/DATA_GOVERNANCE_AND_ETHICS_AUDIT.md`](docs/DATA_GOVERNANCE_AND_ETHICS_AUDIT.md).

---

## Repository Contents (Strict Public Whitelist)

- `scripts/upstream_reconstruction/` (`01`–`13`, `08b`, `README_UPSTREAM.md`): Clean, zero-patient-ID public retrieval and preprocessing scripts that reconstruct all 16 local intermediate tables directly from original upstream sources (`papaemmelab/ipssm`, `papaemmelab/IPSSMstudy`, NCBI GEO, `Karimi-Lab/MDS_MOFA`, `gerstung-lab/MDS-expression`, Europe PMC).
- `scripts/` (`25_v2`–`31_v2`): End-to-end v2/R4A forensic audit, IPSS-M component ablation, unified single-source pure-MDS Cox/Firth/Fine-Gray/Aalen-Johansen inference, shared 20x5 OOF benchmarking (`27e_v2_r4_unified_oof_and_fg.R`), identical-algorithm 5x5 matched random gene-set nulls, strict training-fold `H0_train(t)` calibration/DCA, 300 DPI figure generation, manuscript/SI assembly, mathematical-identity QC audit, and privacy whitelist verification.
- `results/v2_reanalysis/` & `results/ipssm_field_audit_matrix.csv`: Strictly aggregate audit tables (`01b`, `02`, `02b`, `03b`, `04`–`08b`, `09`, `09c`, `10`–`14`, `16`–`23`, and `master_metrics.json`; zero patient-level rows or IDs).
- `docs/`:
  - [`docs/REVISED_ANALYSIS_PLAN_20261225.md`](docs/REVISED_ANALYSIS_PLAN_20261225.md): Frozen post-audit methodological protocol.
  - [`docs/PROTOCOL_DEVIATIONS_20261225.md`](docs/PROTOCOL_DEVIATIONS_20261225.md): Complete `DEV-01`–`DEV-09` post-freeze refinement log.
  - [`docs/DATA_GOVERNANCE_AND_ETHICS_AUDIT.md`](docs/DATA_GOVERNANCE_AND_ETHICS_AUDIT.md): Source-by-source ethics provenance and redistribution boundary audit.
  - [`docs/THREE_PROJECT_BOUNDARY_MATRIX.md`](docs/THREE_PROJECT_BOUNDARY_MATRIX.md): ICMJE multi-manuscript boundary documentation.
  - [`docs/D4_PUBLIC_RELEASE_VERIFICATION_LOG.md`](docs/D4_PUBLIC_RELEASE_VERIFICATION_LOG.md): Automated privacy scan and unauthenticated GitHub verification record.

---

## Upstream Public Data Sources & Local Reconstruction

All underlying patient-level data must be retrieved directly from their original public repositories by the end user under each repository's terms of use:

1. **Official IPSS-M package & benchmark cohort (`N = 2,957`):** `papaemmelab/ipssm` and `papaemmelab/IPSSMstudy` (Bernard et al., *NEJM Evid* 2022).
2. **Shiozawa BMMNC cohort (`n = 94`):** `Karimi-Lab/MDS_MOFA` companion repository (Shiozawa et al., *Blood* 2017; Gerlevik et al., *eLife* 2024). Raw RNA-seq remains under controlled EGA access (`EGAD00001003891`).
3. **Gerstung Oxford CD34+ cohort (`GSE58831` / `MOESM123`):** NCBI GEO `GSE58831`, *Nature Communications* 2015 Supplementary Data (`MOESM123`), and `gerstung-lab/MDS-expression`.
4. **Pellagatti Oxford CD34+ cohorts (`GSE19429`, `GSE114922`):** NCBI GEO `GSE19429` and `GSE114922`, *Blood* 2018 Supplemental Table S1 (`blood843771-suppl1.pdf`), and survival curation from `Karimi-Lab/MDS_MOFA`.
5. **TRIAGE-MDS lower-risk cohort (`GSE220518`, `GSE256394`):** NCBI GEO `GSE220518` (including `meta_MDS.txt`) and `GSE256394` (Rombaut et al., *HemaSphere* 2025).
6. **Cabezon cohort (`GSE152710`):** NCBI GEO `GSE152710` metadata audit only (Cabezon et al., *Clin Epigenetics* 2021).

Run the upstream reconstruction pipeline in [`scripts/upstream_reconstruction/README_UPSTREAM.md`](scripts/upstream_reconstruction/README_UPSTREAM.md) (`01`–`13` + `08b`) to populate local `data/processed/` and `results/triage_gse220518_validation/`, set environment variable `OMICS_DATA_REPOS` to the local mirror holding the downloaded upstream cohorts and extracted `Table_S1_CD34_clinical.csv` from Pellagatti et al. (*Blood* 2018), then run `scripts/25_v2_forensic_audits_and_clean_inputs.py` through `scripts/31_v2_d4_whitelist_audit.py` in sequence (R 4.6.2 session details in `results/v2_reanalysis/22_r_session_info.txt`).

---

## License & Citation

This repository's code and original aggregate benchmark outputs are licensed under the **MIT License** ([`LICENSE`](LICENSE)). Third-party primary datasets remain governed by their original publications and repository terms. Citation metadata is provided in [`CITATION.cff`](CITATION.cff).
