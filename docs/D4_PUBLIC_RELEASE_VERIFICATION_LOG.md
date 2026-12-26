# D4 A+ & R4A Public Release Verification Log (`v1.1.3`)

**Execution Timestamp (UTC):** `2026-12-25`  
**Repository:** `https://github.com/shuragc/beyond-ipssm-mds-multiomics`  
**Audit Scanner:** `scripts/31_v2_d4_whitelist_audit.py`

---

## 1. Automated Strict-Whitelist Privacy & Zero-Case-Row Scan

- **Whitelist Scope:** `72` files total:
  - Top-level metadata (`4`): `.gitignore`, `CITATION.cff`, `LICENSE`, `README.md`
  - Governance, protocol & audit documentation (`5`): `docs/DATA_GOVERNANCE_AND_ETHICS_AUDIT.md`, `docs/D4_PUBLIC_RELEASE_VERIFICATION_LOG.md`, `docs/PROTOCOL_DEVIATIONS_20261225.md`, `docs/REVISED_ANALYSIS_PLAN_20261225.md`, `docs/THREE_PROJECT_BOUNDARY_MATRIX.md`
  - Self-contained zero-patient-ID upstream reconstruction pipeline (`16`): `scripts/upstream_reconstruction/` (`01`–`13`, including `04_run_ipssm_completeness_audit.py` and `08b_build_gse19429_183_overlap_flag.R`, plus automated `GSE114922_Count_table.txt.gz` download and `README_UPSTREAM.md` — reconstructing all 16 intermediate tables locally directly from original public sources with zero unused JSON reads)
  - Complete v2/R3/R4A forensic audit, unified OOF/Ridge/Calibration/DCA/Fine-Gray, figure, manuscript, identity-QC, and whitelist scripts (`13`): `scripts/25_v2_*` through `scripts/31_v2_*` (including `scripts/27e_v2_r4_unified_oof_and_fg.R` and mirror-optional `data/raw/` + optional `$OMICS_DATA_REPOS` path resolution across `25`, `26`, `26b`, `27`, `27b`–`27d`, with harmonized `data/raw/supplementary/gerstung_2015/ncomms6901-s2.xlsx`)
  - Strictly aggregate audit & benchmark tables (`34`): `results/ipssm_field_audit_matrix.csv` and `33` strictly aggregate files under `results/v2_reanalysis/` including `master_metrics.json` (with `04b` aggregated into 2 mechanism rows and `04d` aggregated into 4 gene-frequency rows — **zero case-level rows**)
- **Explicitly Excluded From Public Tracking & Archive:**
  - `data/raw/` and `data/processed/` (all 18 legacy patient-level CSVs including `ipssm_matched_id` cross-linked tables)
  - `results/ipssm_audit_detailed.json`, `results/prototype_validation/`, `results/route1_synthesis/`, `results/triage_gse220518_validation/`
  - `results/v2_reanalysis/clean_inputs/`, `01_oxford_survival_conflict_audit.csv`, `03_gse114922_overlap_audit.csv`, `09b_compartment_sample_scores_v2.csv`, `15_shared_outer_folds.csv`
  - Unpublished manuscripts, submission packages, `HANDOVER_ANTIGRAVITY.md`, `ROUNDTABLE_*.md`, and legacy v1 scripts/docs
- **Scanner Result (`scripts/31_v2_d4_whitelist_audit.py`):**
  - Forbidden paths: **`0`**
  - Individual patient/sample IDs (`E-H-######`, `I-H-######`, `PV###`, `PD####`, `MDS###`, `UPN###`, `PEL2031A###`, `GSM######+`): **`0`**
  - Case-level rows in public `04b`/`04d`/`master_metrics.json`: **`0`**
  - Hardcoded local host paths: **`0`**
  - Secrets / tokens: **`0`**

---

## 2. Single-Commit Orphan History Rewrite, Legacy Removal & `v1.1.3` Release Verification

1. **Clean Single-Commit Orphan `main`:** Public `origin/main` is rewritten as a single-commit orphan root history (`0` parent commits; `commit_count = 1`) containing strictly the 72 whitelisted files (`0` patient-level files, `0` case-level rows in reachable history).
2. **Legacy Releases (`v1.0.0`–`v1.1.2`) Removed:** Deleted legacy GitHub Releases & tags `v1.0.0`, `v1.1.0`, `v1.1.1`, and `v1.1.2` (eliminating legacy patient-level releases and superseded snapshots so only the clean single-commit `v1.1.3` release remains).
3. **Clean Release `v1.1.3` Published:** Created tag and GitHub Release `v1.1.3` from the single-commit orphan `main` branch. Local `git archive` release bundle (`beyond-ipssm-mds-multiomics-v1.1.3-clean.zip`) verified `0` violations across all `72` files via `scripts/31_v2_d4_whitelist_audit.py --zip`.
4. **Unauthenticated GitHub API Verification (`urllib`, zero credentials):**
   - `GET /repos/shuragc/beyond-ipssm-mds-multiomics/commits?sha=main`: **`HTTP 200`**, `commit_count = 1`, `parents = 0`
   - `GET /repos/shuragc/beyond-ipssm-mds-multiomics/contents/data/processed?ref=main`: **`HTTP 404 Not Found`**
   - `GET /repos/shuragc/beyond-ipssm-mds-multiomics/releases/tags/v1.0.0`: **`HTTP 404 Not Found`**
   - `GET /repos/shuragc/beyond-ipssm-mds-multiomics/releases/tags/v1.1.3`: **`HTTP 200`**
   - `GET /repos/shuragc/beyond-ipssm-mds-multiomics/git/trees/v1.1.3?recursive=1`: **`HTTP 200`**, `72` whitelisted blobs (`0` forbidden)
5. **Residual GitHub Unreachable-Object Cache Disclosure (Transparent Audit):**
   - Detached prior remote SHAs (e.g., `f956535`) may remain temporarily cached in GitHub's unreachable-object storage until cleared by GitHub Support or repository recreation; no branch, tag, release, or reachable parent commit references them.

---

## 3. Zenodo Status & Pre-Submission Owner Action

- **Local Network Observation:** Automated API and DNS checks from the build host (`EVAX`) could not reach `zenodo.org` (`WinError 10054` / `curl exit 6: Could not resolve host: zenodo.org`), so Zenodo API actions could not be executed programmatically from this environment.
- **Mitigation Applied Immediately (Zero Premature Claims & Zero Legacy Links):**
  - Clean `git archive` release bundle (`beyond-ipssm-mds-multiomics-v1.1.3-clean.zip`) was generated locally and verified with **0 violations** across all 72 files via `scripts/31_v2_d4_whitelist_audit.py --zip`.
  - Manuscript `Data Availability`, `README.md`, `CITATION.cff`, and public governance logs **intentionally cite ONLY the live-verified clean GitHub Release `v1.1.3`** and **omit links/identifiers to the deprecated legacy Zenodo `v1.0.0` snapshot** until the PI restricts legacy `v1.0.0` access and uploads `v1.1.3` via Zenodo web UI from a Zenodo-reachable network.
