# Data Governance, Source Ethics Verification & Public Repository Audit (`M15` / `M_new6` / `F_new3` / `D4 A+`)

**Audit Date:** `2026-12-25` | **Host:** `EVAX`  
**Status:** **Chair Binding Ruling `D4 A+` & `R4A` Executed on GitHub (single-commit orphan `v1.1.3` clean 72-file whitelist + zero case-level rows + self-contained zero-PID `scripts/upstream_reconstruction/` + removal of legacy releases `v1.0.0`–`v1.1.1`, unauthenticated HTTP verification logged in `docs/D4_PUBLIC_RELEASE_VERIFICATION_LOG.md`)**; Zenodo `v1.1.3` archive generated locally and pending owner web-UI upload / `v1.0.0` restriction because `zenodo.org` was unreachable from the local build network (manuscript Data Availability intentionally cites ONLY the verified clean GitHub `v1.1.3` release and does not link to deprecated Zenodo `v1.0.0`).

---

## 1. Source-by-Source Original Ethics & Data Reuse Audit

Per Codex `M15`, unverified blanket statements asserting that all participants across all eight public studies provided written informed consent are excluded from the manuscript. Verified source-level provenance for each public dataset:

| Public Resource | Original Publication & Repository | Verified Ethics / Consent & Access Provenance | Public Redistribution Boundary |
| :--- | :--- | :--- | :--- |
| **`IPSSMstudy`** (`N = 2,957`) | Bernard et al., *NEJM Evid* 2022 (`papaemmelab/IPSSMstudy`, GitHub / cBioPortal) | Multi-center IWG-PM de-identified clinical-molecular dataset approved by participating institutional ethics committees per original report; open research repository with anonymized cohort IDs. | Do **not** publicly redistribute patient-level cross-linked ID maps (`ipssm_matched_id`) linking IPSSMstudy IDs back to institutional study IDs. |
| **Shiozawa `BMMNC94` / Full 214** | Shiozawa et al., *Blood* 2017; Gerlevik et al., *eLife* 2024 (`Karimi-Lab/MDS_MOFA`, GitHub) | Pavia/Kyoto multi-center MDS cohort; de-identified clinical/genotype/pathway summary tables released via `Karimi-Lab/MDS_MOFA`; raw RNA-seq remains under controlled EGA access (`EGAD00001003891`, DAC `EGAC00001000150`). | MIT code license does **not** grant third-party clinical data redistribution rights; users fetch directly from upstream `Karimi-Lab/MDS_MOFA`. |
| **Gerstung 2015 (`GSE58831`)** | Gerstung et al., *Nat Commun* 2015 (`MOESM123` / `GEO GSE58831`) | Oxford/Cambridge/Sanger de-identified MDS cohort (partially overlapping Papaemmanuil *Blood* 2013 and Pellagatti *Leukemia* 2010); public GEO + *Nat Commun* supplementary tables. | Users obtain raw supplementary tables directly from *Nat Commun* / GEO; no cross-linked ID tables redistributed. |
| **TRIAGE-MDS (`GSE220518` / `GSE256394`)** | Rombaut et al., *HemaSphere* 2025 (`GEO GSE220518` / `GSE256394`, EUMDS) | EUMDS prospective registry lower-risk MDS cohort (ethics approval per EUMDS consortium and *HemaSphere* 2025); de-identified RNA-seq counts & `meta_MDS.txt` released on GEO; full longitudinal IPSS-M/OS controlled by EUMDS. | Do not redistribute bundled patient-level matrices; direct users to NCBI GEO `GSE220518`. |
| **Pellagatti 2018 (`GSE114922`)** | Pellagatti et al., *Blood* 2018 (`GEO GSE114922`, `blood843771-suppl1.pdf`) | Oxford MDS CD34+ cohort approved by local ethics committees per *Blood* 2018; RNA-seq matrices on GEO + patient-level Table S1 in *Blood* supplemental PDF. | Reference upstream GEO & *Blood* supplement directly; `scripts/25` reads local extracted CSV at runtime with zero embedded patient rows. |
| **Pellagatti 2010 (`GSE19429`)** | Pellagatti et al., *Leukemia* 2010 (`GEO GSE19429`; survival via `Karimi-Lab/MDS_MOFA`) | Oxford CD34+ microarray cohort approved by local ethics committees per *Leukemia* 2010; expression on GEO, curated survival file on `Karimi-Lab/MDS_MOFA`. | Reference upstream GEO & `Karimi-Lab/MDS_MOFA` directly. |
| **Cabezon 2021 (`GSE152710`)** | Cabezon et al., *Clin Epigenetics* 2021 (`GEO GSE152710`, CETLAM) | CETLAM MDS-09 cohort approved by institutional ethics committee per *Clin Epigenetics* 2021; de-identified methylation metadata on GEO. | Metadata audit only; zero patient-level data stored. |

---

## 2. Remediation Inventory (`F_new3` & `D4 A+` Executed Status)

| Risk Tier | Former Public Exposure in Legacy `v1.0.0` / Draft | `D4 A+` Action Executed (`2026-12-25`) | Verification Status |
| :---: | :--- | :--- | :---: |
| **High** | `data/processed/**` (18 files, including 6 with `ipssm_matched_id`) | Removed from public GitHub via `.gitignore` + clean orphan history rewrite (`main`) + deletion of legacy GitHub Release/tag `v1.0.0` | **VERIFIED (HTTP 404 on GitHub)** |
| **High (`F_new3`)** | `scripts/25_v2_forensic_audits_and_clean_inputs.py` embedded 82-row Table S1 literal | Refactored to read local `Table_S1_CD34_clinical.csv` dynamically at runtime; zero embedded patient rows | **VERIFIED (0 regex hits)** |
| **Med** | `results/ipssm_audit_detailed.json`, `results/route1_synthesis/06b_*`, `results/triage_gse220518_validation/gse220518_169_multimodal.csv`, `results/prototype_validation/oof_*.csv` | Excluded via strict public whitelist (`scripts/31_v2_d4_whitelist_audit.py`) and removed from GitHub history | **VERIFIED (0 tracked)** |
| **Med (`F_new3`)** | Case-level rows / individual IDs in `04b_ipssm_benchmark_3outliers.csv`, `04d_shiozawa_focal_del_audit.csv`, `master_metrics.json`, manuscript/SI | Aggregated strictly into mechanism-level (`04b`: 2 mechanism rows) and gene-frequency (`04d`: gene counts only) summaries; zero case-level rows and zero patient IDs across `master_metrics.json` and all 4 SP DOCX files | **VERIFIED (0 case rows / 0 regex hits)** |
| **Med (`M_new19`)** | Public `scripts/25` depended on 16 local intermediate tables not rebuilt by public scripts | Added clean zero-PID `scripts/upstream_reconstruction/` (`01`–`13` + `08b` + `README_UPSTREAM.md`) reconstructing all 16 intermediate tables locally from original public sources | **VERIFIED (0 PIDs / 16/16 producers)** |
| **Med** | `results/v2_reanalysis/clean_inputs/`, `01_oxford_survival_conflict_audit.csv`, `03_gse114922_overlap_audit.csv`, `09b_compartment_sample_scores_v2.csv`, `15_shared_outer_folds.csv` | Strictly excluded from public GitHub whitelist (retained locally only for primary host auditability) | **VERIFIED (0 tracked)** |
| **Pending External UI** | Deprecated Zenodo snapshot `v1.0.0` (legacy archive) | Local network cannot resolve `zenodo.org`; clean `beyond-ipssm-mds-multiomics-v1.1.3-clean.zip` built & zero-PID verified locally; **manuscript Data Availability and `README.md`/`CITATION.cff` intentionally omit deprecated Zenodo `v1.0.0` links** until PI restricts legacy `v1.0.0` and uploads `v1.1.3` via Zenodo web UI | **PENDING OWNER WEB UI** |
