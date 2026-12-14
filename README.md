# Beyond IPSS-M: Multi-Cohort Transcriptomic and Multi-Omic Incremental Risk Stratification in Myelodysplastic Neoplasms (MDS)

[![DOI](https://zenodo.org/badge/doi/10.5281%2Fzenodo.25173254.svg)](https://doi.org/10.5281/zenodo.25173254)

Reproducible Python and R pipeline, 41-variable official IPSS-M field completeness audit, cross-cohort overlap deduplication, and out-of-fold cross-validated transcriptomic incremental risk stratification prototype for Myelodysplastic Neoplasms (MDS).

面向骨髓增生异常综合征（MDS）下一代多组学/多模态危险分层研究的数据核查、官方 IPSS-M 基准复现与转录组增量验证工作区。

---

## Authors & Submission Metadata

- **Authors:** Chao Guo (ORCID: [0000-0003-3729-4594](https://orcid.org/0000-0003-3729-4594)), Ya-yue Gao, Zhen-ling Li
- **Affiliation:** Department of Hematology, China-Japan Friendship Hospital
- **Corresponding Author:** Chao Guo ([guochao@cjfh.org.cn](mailto:guochao@cjfh.org.cn))
- **Funding:** Not applicable.
- **Statement on Conflict of Interest:** No conflict of interest was reported.
- **Code Repository:** https://github.com/shuragc/beyond-ipssm-mds-multiomics (Release `v1.0.0`: https://github.com/shuragc/beyond-ipssm-mds-multiomics/releases/tag/v1.0.0)
- **Zenodo Archive DOI (`v1.0.0`):** [10.5281/zenodo.25173254](https://doi.org/10.5281/zenodo.25173254) (Record: https://zenodo.org/record/25173254; Concept DOI: [10.5281/zenodo.25173253](https://doi.org/10.5281/zenodo.25173253))
- **Submission Statements:** See [`docs/SUBMISSION_METADATA.md`](docs/SUBMISSION_METADATA.md)

---

## Repository Structure

- `scripts/`: End-to-end reproducible Python 3.12 (standard library) and R 4.6.2 analysis scripts (`01`–`13`):
  - `01`–`04`: Public cohort retrieval (`papaemmelab/ipssm`, `papaemmelab/IPSSMstudy`, NCBI GEO `GSE58831`/`GSE19429`/`GSE114922`/`GSE220518`/`GSE256394`/`GSE256396`/`GSE152710`, `gerstung-lab/MDS-expression`, `Karimi-Lab/MDS_MOFA`, Europe PMC supplements) and 41-variable official IPSS-M completeness & fingerprint overlap audit.
  - `05`–`10`: Official IPSS-M calculation (`r = 0.9998`, MAE = `0.0008` on `IPSSMstudy`), prespecified transcriptomic feature extraction, out-of-fold (OOF) nested cross-validation, missing-gene sensitivity analysis, and publication-grade figures.
  - `11a`–`13`: Phase B third-cohort validation (`TRIAGE-MDS GSE220518`, n=169 LR-MDS BMMNC RNA-seq) and `GSE114922` (n=82 MDS + 8 controls CD34⁺ RNA-seq) preprocessing.
  - `14a`–`17`: Route 1 publication synthesis — published epigenetic clock CpG export (`epiTOC`/`epiTOC2`/`HypoClock`/`epiCMIT`/`RepliTali`) & `GSE256394` streaming script, DerSimonian-Laird random-effects meta-analysis, event-weighted Stouffer synthesis, OOF Decision Curve Analysis (DCA), 57,773-gene compartment misannotation proof (`GSE220518` vs `GSE114922`), 4th-cohort strictly non-overlapping survival replication (`GSE19429 \ GSE58831`, n=61), and 5 multi-panel 300 DPI publication figures (PNG + PDF).
- `results/route1_synthesis/`: Random-effects meta-analysis tables, Stouffer synthesis, OOF DCA/Brier tables, 57,773-gene compartment proof, 4th-cohort replication, and 5 publication-grade 300 DPI figures (`results/route1_synthesis/figures/`).
- `manuscript/`: Complete Route 1 submission package (`01_Manuscript_BiB_Beyond_IPSSM.md` for *Briefings in Bioinformatics*, `02_BriefReport_HemaSphere_BloodAdvances.md` for *HemaSphere* / *Blood Advances*, and `03_Cover_Letter_and_TRIPOD_AI_Checklist.md`).
- `data/metadata/`: Structured fetch logs and PMC supplementary table catalogs (JSON).
- `data/processed/`: Audited intermediate CSV tables, official IPSS-M inputs/scores, and harmonized multi-modal modeling matrices. *(Note: Third-party raw archives under `data/raw/` are excluded via `.gitignore` and reproduced automatically by running `scripts/01`–`11c`.)*
- `results/`: Quantitative audit matrices (`ipssm_field_audit_matrix.csv`, `ipssm_audit_detailed.json`), prototype validation results & figures (`results/prototype_validation/`), and `GSE220518` validation outputs (`results/triage_gse220518_validation/`).
- `docs/`:
  - [`docs/dataset_ipssm_audit_report.md`](docs/dataset_ipssm_audit_report.md): 41-variable IPSS-M completeness & cross-cohort overlap audit report.
  - [`docs/prototype_validation_report.md`](docs/prototype_validation_report.md): Official IPSS-M baseline reproduction & incremental transcriptomic validation report.
  - [`docs/phase_b_expansion_summary.md`](docs/phase_b_expansion_summary.md): Three-cohort cross-platform convergence summary (`Shiozawa`, `Gerstung`, `TRIAGE-MDS GSE220518`).
  - [`docs/SUBMISSION_METADATA.md`](docs/SUBMISSION_METADATA.md): Standardized manuscript submission statements (Authors, Affiliation, Correspondence, ORCID, Funding, COI, Data & Code Availability).
  - Controlled-access application templates: [`docs/EGA_EGAD00001003891_DAC_application.md`](docs/EGA_EGAD00001003891_DAC_application.md), [`docs/EUMDS_TRIAGE_MDS_data_request_letter.md`](docs/EUMDS_TRIAGE_MDS_data_request_letter.md), and `01_data_access_application/`.

---

## Reproducibility (Windows PowerShell)

```powershell
# Phase 1: Public data retrieval & 41-variable IPSS-M completeness audit
python -u scripts/01_fetch_ipssm_schema_and_benchmark.py
python -u scripts/02_fetch_geo_github_cohorts.py
python -u scripts/03b_fetch_pmc_supplements_and_karimi.py
python -u scripts/03c_extract_gerstung_and_fetch_epmc_zips.py
Rscript scripts/04a_export_rda_to_csv.R
python -u scripts/04_run_ipssm_completeness_audit.py

# Phase 2: Official IPSS-M scoring, prespecified transcriptomic features & OOF validation
python -u scripts/05_prep_expression_and_verify_codings.py
python -u scripts/06_prepare_ipssm_inputs.py
Rscript scripts/07_compute_official_ipssm.R
Rscript scripts/08_extract_transcriptome_features.R
Rscript scripts/09_evaluate_incremental_value.R
Rscript scripts/10_plot_prototype_validation.R

# Phase B: TRIAGE-MDS (GSE220518) & Pellagatti (GSE114922) validation pipeline
python -u scripts/11a_check_geo_downloads_and_local_supps.py
python -u scripts/11b_extract_triage_and_download_geo_matrices.py
python -u scripts/11c_stream_gse114922_tpm_and_extract_gse220518.py
Rscript scripts/12_validate_triage_gse220518.R
Rscript scripts/12b_fair_baseline_gse220518.R
Rscript scripts/13_prep_gse114922_and_ingest_pmc.R

# Route 1 Publication Synthesis: Meta-analysis, OOF DCA, 4-Trap Audit & 300 DPI Figures
Rscript scripts/15_meta_analysis_and_dca.R
Rscript scripts/16_route1_deep_audit_and_replication.R
Rscript scripts/17_generate_publication_figures.R
```

---

## Citation & License

This repository is licensed under the **MIT License** (see [`LICENSE`](LICENSE)). Citation metadata is provided in [`CITATION.cff`](CITATION.cff).
