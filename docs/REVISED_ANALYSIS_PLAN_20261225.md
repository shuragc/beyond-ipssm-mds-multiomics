# Frozen Dated Revised Analysis Plan (Post-Roundtable Protocol v2.0)

- **Protocol Freeze Timestamp:** `2026-12-25 12:15 (Asia/Shanghai)` on primary host `EVAX`
- **Authority:** Chair (PI) binding ruling (`D1 A; D2 A; D3 A; D4 [local audit first]; D5 A`) following 2-round adversarial Research Roundtable (`ROUNDTABLE_Hematol_Oncol_创新性价值局限性评估.md`, Codex `session_id: 01a2ab05`).
- **Transparency Disclosure (`M_new4`):** Because this revision follows inspection of prior cohort results, this document is explicitly designated a **dated post-audit revision protocol**—**not** a prospective pre-registration. To control post-hoc selection bias, **every evaluated model, endpoint, missing-data scenario, and negative/null outcome specified below will be exported in full** to locked machine-readable tables (`results/v2_reanalysis/`) and reported without selective omission.

---

## 1. Unified Explicit Disease-Scope Dictionary (`F2`)

All primary analyses are restricted strictly to **unified pure MDS** using an explicit whitelist (`PURE_MDS_WHITELIST`). Any non-MDS overlap neoplasm (`AML-MDS`, `CMML`, `CMML-1`, `RARS-T`, `MDS/MPN`) or missing/unclassified diagnosis (`NA`, `""`, `Unknown`) is **explicitly excluded** from primary analyses (mixed myeloid populations are retained strictly as supplementary sensitivity analyses):

- **Explicit Pure-MDS Whitelist (case-insensitive exact normalized match):**
  - `RA`, `RARS`, `RCMD`, `RCMD-RS`, `RCUD`, `MDS-U`, `MDSdel(5q)`, `5q-`, `5q-Syndrome`, `RAEB`, `RAEB-1`, `RAEB 1`, `RAEB1`, `RAEB-2`, `RAEB 2`, `RAEB2`.
- **Explicitly Excluded Categories (logged per cohort):**
  - Shiozawa BMMNC94: `CMML-1` (11), `AML-MDS` (6), `RARS-T` (4) → `73` pure MDS (`67` non-overlapping with `IPSSMstudy`; valid LFS/OS audited programmatically).
  - Gerstung 2015 (`GSE58831` 91 expr-paired): `AML-MDS` (5), `RARS-T` (2), `CMML` (1) → `83` pure MDS (fixing prior omission of 2 `RARS-T`).
  - TRIAGE-MDS (`GSE220518` 169 progression-annotated): `CMML-1` (3; all non-progressors) → `166` pure MDS (`30` `MDSp`, `136` stable `MDS`).
  - `GSE114922` (`blood843771-suppl1.pdf` Table S1, 82 patients): `CMML` (4) → `78` pure MDS (`75` valid positive follow-up, `20` deaths; audited strictly for field completeness & Oxford overlap, no underpowered survival benchmark).

---

## 2. Forensic Data & Overlap Audits (`F1`, `M2`, `M3`, `M11`, `M12`, `M16`)

1. **Oxford 91-Patient Survival Source Audit (`F1`):**
   - Generate `results/v2_reanalysis/01_oxford_survival_conflict_audit.csv` aligning all 91 expression-paired Gerstung (`GSE58831` / `MOESM123`) patients against `Karimi-Lab` `GSE19429_survival_df.Rda` and `Pellagatti 2018` (`GSE114922 Table S1`), documenting GSM links, `Survival_days`, `Status`, `AML_progression_days` (including negative `-658` days), and exact death-status / death-time discrepancies (`14/84` status conflicts; `8/21` both-dead >30 d).
   - **Action:** Remove `GSE19429` remaining 61 patients from all primary validation claims and main figures; report the conflict audit transparently as a core empirical limitation of public Oxford MDS survival resources.
2. **Machine-Generated Cohort & Patient Flow Matrix (`M2`):**
   - Export `results/v2_reanalysis/02_cohort_patient_flow_and_fields.csv` explicitly separating: raw archival records, nested subsets (e.g., Shiozawa 94 ⊂ Full 214), GEO metadata vs bundled/supplement files vs controlled fields (e.g., TRIAGE 3/41 GEO vs 9/41 bundled `meta_MDS.txt`; `GSE114922` 3/41 GEO vs 12/41 PDF Table S1), explicit/probable overlap counts, pure-MDS counts, and endpoint-specific valid N / events. Drop `"384 unique patients"`.
3. **Deterministic Fingerprint Multiplicity & Stratified False-Match Audit (`M3`):**
   - Log all 1-to-1 and 1-to-many matches across Shiozawa, Gerstung, and `GSE114922` vs `IPSSMstudy`.
   - Evaluate false-match rate using **stratified negative controls preserving realistic clinical correlation structure** (within-stratum patient shuffling & 5-gene all-WT subgroup stress-test), plus **orthogonal 2×2 ablation** (fixing pure MDS while toggling deduplication vs fixing deduplication while toggling disease scope) paired with `B = 500` event-matched random patient removals.
   - Label matches `"probable cross-cohort matches"` (never `"verified duplicates"` / `"leak-free"`).
4. **`GSE114922` Exact Overlap & Field Audit (`M16`):**
   - Programmatically parse all 82 rows of `Table S1` (`blood843771-suppl1.pdf` p. 7), verify exact `(Status, Days)` and clinical+splicing overlap with `GSE19429`/`GSE58831`/`IPSSMstudy` (`69/82` union overlap; `n = 9` non-overlapping pure MDS with `1` death), archive exact machine counts in `03_gse114922_overlap_audit.csv`, and stop (no survival modeling; `GSE256394` methylation deferred).
5. **Official IPSS-M 2,701-Patient Benchmark Outlier Audit (`M12` / `M_new3`):**
   - Export exact summary (`r`, `MAE`, max abs diff `1.70`, 6-category concordance `2,700/2,701 = 99.96%`, and exact anonymized 3-case forensic table documenting `IPSSM_Outlier_1` `df_mut.tsv TP53mono=1` vs `IPSSMprocess.R TP53multi=1` delta `1.180/ln(2) = 1.702`, and `IPSSM_Outlier_2`/`IPSSM_Outlier_3` sharing `HB = 4.0` floor without overclaiming unobserved values).

---

## 3. IPSS-M Variable-Group Ablation, Variant Mapping & Low-Risk Migration (`F3`, `M9`)

1. **Component-Wise Missing-Field Ablation (`F3`):**
   - On **fixed identical patient sets** (Gerstung pure non-ov LFS/OS and Shiozawa pure non-ov LFS/OS), hold all other fields at `mean` and independently vary `best / mean / worst` for:
     - (a) Clinical + Cytogenetics only (`HB`, `PLT`, `BM_BLAST`, `CYTO_IPSSR`);
     - (b) `TP53` allelic fields only (`TP53mut`, `TP53maxvaf`, `TP53loh`);
     - (c) Residual 15-gene block only (`nRes2`);
     - (d) **`MLL_PTD` only** (explicit shift-invariance unit test verifying exact zero change in linear predictor ranking and Cox `adj-HR`/`C-index` when `MLL_PTD` is 100% missing);
     - (e) All missing fields simultaneously.
2. **Shiozawa Variant-Mapping & Complex-Karyotype Sensitivity (`F3`):**
   - Re-score Shiozawa under: (i) baseline mapping, (ii) **strict sequence mutations only** (excluding focal deletions for `DNMT3A`, `ETV6`, `NF1`, `SRSF2`, etc.), and (iii) **`complex = NA`** vs `n_cna >= 3` proxy.
3. **Lower-Risk IPSS-M Migration & Exploratory Subgroup Audit (`M9`):**
   - Export complete `best / mean / worst` 6-tier risk migration matrices for pure-MDS Shiozawa and Gerstung (quantifying dynamic LR collapse, e.g., Gerstung `worst = 0`).
   - Distinguish **fixed `mean`-LR subset switching score scenario** vs **dynamically redefined LR subset**; report AML vs non-AML deaths; use **unified prespecified median splits only** (no post-hoc tertiles) in SI Figure S2 with step-function CIs, censoring ticks, and at-risk tables.

---

## 4. Compartment Verification Fix (`F4`, `M11`)

- Recompute all 16 markers between `GSE220518` (`n = 192`: `185 LR-MDS` + `7 CTRL`) and `GSE114922` (`n = 90`: `82 MDS` + `8 Healthy`) from original matrices in `C:\omics_data_repos\` using numerically stable two-sided asymptotic normal tail `2 * pnorm(-abs(z))` with continuity and ties correction (`W`, `Z`, rank-biserial `r`, exact `p`), plus export per-sample `CD8A`.
- Run **MDS-only sensitivity** (excluding all healthy controls: `185` vs `82`) and **pure-MDS-only sensitivity** (`182` vs `78`).
- Frame strictly as **orthogonal transcriptomic corroboration of internal GEO record conflict (`Series_overall_design` `"185 BM MNC RNA"` / paper Methods vs GSM `char_cell_line = CD34+`)**, reporting all 16 markers equally (including `HLF`, `AVP`, `NKG7`) and explicitly disclosing CPM vs TPM length-normalization and cohort-platform confounding.

---

## 5. Unified Shared-Fold OOF Benchmarking, OOF Artifact Audit, Calibration, DCA & Diagnostics (`D1 A`, `D3 A`, `M5–M10`, `M12–M13`, `M_new1–M_new5`)

1. **Saved Shared Outer Folds & Strict In-Fold Preprocessing (`M5`):**
   - Generate and save ONE deterministic `20 × 5` stratified outer-fold matrix per pure-MDS cohort (`Shiozawa pure non-ov LFS/OS`, `Gerstung pure non-ov LFS/OS`, `TRIAGE pure MDS 166 MDSp`).
   - Compute ALL data-dependent preprocessing (PCA loadings for Aging/Inflammaging, multi-component domain z-scaling, composite axis differences, and inner 5-fold `glmnet` `λ`) **strictly inside each training fold**.
   - Log fold-level event counts, selected `λ`, and `glmnet` non-convergence / failure counts (`n_fail`, zero silent fallback).
2. **OOF Evaluation Artifact Investigation (`M6`, `M_new2`):**
   - **TRIAGE binary models (including `is_RAEB1` alone):** Report (i) fixed-direction indicator AUC, (ii) **within-fold mean AUC**, (iii) repeat-mean AUC, and (iv) **pooled OOF AUC**, accompanied by a 500-iteration stratified-CV simulation explicitly quantifying stratum-conditional tie-breaking distortion!
   - **Shiozawa & Gerstung Cox models:** Report (i) **fixed official IPSS-M raw score C-index** (no refit), (ii) **within-fold comparable-pair weighted OOF C-index**, and (iii) **pooled OOF `lp_avg` C-index**, testing directly whether cross-fold linear predictor scale shift induces Cox OOF distortion!
3. **Tiered Uncertainty & Random Gene-Set Null (`D3 A`, `M7`, `M12`, `M_new5`):**
   - **Core prespecified single axes:** Full-pipeline patient-level bootstrap (`B = 200`) where **duplicated patients are bound to the same outer fold by original patient ID** (eliminating cross-fold bootstrap leakage per `M_new5`), reported alongside conditional fixed-OOF paired bootstrap (`B = 400`) and repeat-level distribution.
   - **Nested Ridge (`glmnet`, IPSS-M unpenalized):** Same-fold paired `ΔC`, repeat-level median & IQR, % repeats > 0, and failure rate (strictly descriptive stability stress-test; drop universal-overfitting claims).
   - **External comparators & random null:** Rename `LSC17`/`Aging` to external comparator models (reporting exact platform gene coverage), and benchmark **`B = 200` random gene sets matched by size, mean expression, and variance** to `EMK`/`IMP`/`TIS` on identical outer folds.
4. **Calibration & 11-Threshold DCA (`M8`):**
   - Filter thresholds in integer basis points (`100` to `350` step `25` → asserted `nrow == 11`).
   - Mark thresholds with `< 5` high-risk patients as `NA` and **lock identical shared evaluable thresholds** across baseline and enhanced models.
   - Report 2-year / 3-year OOF `CITL`, `calibration slope` (95% CI), IPCW Brier score, and effective at-risk counts.
5. **Inference Diagnostics & No Cross-Lineage Pooling (`D1 A`, `M10`, `M13`):**
   - Run `cox.zph` (global & term p-values) across all pure-MDS Cox models.
   - Run **Aalen–Johansen & Fine–Gray (`cmprsk::crr`) competing-risk models** on Shiozawa pure MDS (AML transformation [event 1] vs non-AML death [event 2] at time `LFS`, verified 100% clean event ordering: `AML=1` strictly `LFS < OS`, `AML=0 & Death=1` strictly `LFS == OS`).
   - Run exact **Firth penalized logistic regression** (Jeffreys-prior bias-reduced IRLS) on TRIAGE pure MDS 166 (`is_RAEB1 + 10Mut`, handling `IDH1` 2 MUT / 0 `MDSp` quasi-complete separation).
   - **Strictly NO cross-lineage pooled HR** in Main Text or SI (`D1 A`); SI displays only the complete 4-cell (LFS/OS × RAEB-1/10Mut) directional Stouffer table using both standard and Firth Z inputs.

---

## 6. Target Journal Layout & Automated Zero-Hardcoding Build (`D2 A`, `D5 A`, `M14`, `m5`)

- **Target:** *Hematological Oncology* (Wiley) — **Original Article**, Hybrid Traditional Subscription (`0 USD APC`).
- **Hard Format Compliance:** Main text **2,800–2,950 words** (`≤ 3,000`), **unstructured abstract `< 300` words**, **6 main display items (`2 Tables + 4 Figures`)**:
  - `Table 1`: 8-resource patient flow, stratified IPSS-M field completeness (GEO / bundled / controlled), and verified overlap.
  - `Table 2`: Unified pure-MDS single-cohort OOF benchmarking (within-fold vs pooled), calibration (`CITL`/slope/Brier), and 11-threshold DCA.
  - `Figure 1`: 41-variable IPSS-M audit heatmap + overlap/2×2 disease-scope ablation + compact `GSE220518` compartment record discrepancy inset.
  - `Figure 2`: Official IPSS-M missing-field sensitivity (6-tier risk migration + variable-group ablation proving `MLL_PTD` shift invariance).
  - `Figure 3`: Unified pure-MDS single-cohort IPSS-M-adjusted forest plots across `best/mean/worst` scenarios.
  - `Figure 4`: Same-fold paired OOF incremental benchmarking (single-axis vs Ridge vs comparators vs random-set null) + OOF evaluation artifact comparison + Calibration/DCA.
- All manuscript numbers auto-loaded from `results/v2_reanalysis/master_metrics.json` with zero hardcoded drift (`m5`).
