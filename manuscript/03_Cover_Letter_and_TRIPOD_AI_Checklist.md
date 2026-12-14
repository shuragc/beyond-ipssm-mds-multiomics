# Cover Letter & TRIPOD+AI Submission Compliance Package

---

## Part 1. Ready-to-Submit Cover Letter (*Briefings in Bioinformatics*)

**Date:** December 14, 2026

**To:** Editorial Board, *Briefings in Bioinformatics*

**Re:** Submission of Problem Solving Protocol / Original Research Article — *"Auditing and Benchmarking Transcriptomic Risk Stratification Beyond IPSS-M in Myelodysplastic Neoplasms: Four Methodological Pitfalls, Cross-Cohort Meta-Analysis, and an Open Reproducible Framework"*

Dear Editors,

We are pleased to submit our manuscript entitled *"Auditing and Benchmarking Transcriptomic Risk Stratification Beyond IPSS-M in Myelodysplastic Neoplasms: Four Methodological Pitfalls, Cross-Cohort Meta-Analysis, and an Open Reproducible Framework"* for consideration in *Briefings in Bioinformatics*.

Following the introduction of the Molecular International Prognostic Scoring System (IPSS-M), intense interest has emerged in integrating bone marrow transcriptomic and multi-omic signatures to refine risk stratification in myelodysplastic neoplasms (MDS). However, secondary benchmarking across public MDS cohorts is currently vulnerable to four under-recognized methodological hazards that directly compromise reproducibility: (1) hidden patient overlap between anonymized cohorts and the 2,957-patient IPSS-M derivation dataset (`IPSSMstudy`), as well as 73% explicit overlap between `GSE58831` and `GSE19429`; (2) missing high-weight molecular inputs (`MLL-PTD`, *TP53* multi-hit allelic status) that induce wide IPSS-M uncertainty bounds and unstable incremental gains; (3) repository metadata errors—exemplified by `GSE220518`, labeled `CD34+` in GEO sample characteristics despite computationally verified bulk BMMNC composition across 57,773 shared genes (`CD34` `p = 1.06 × 10⁻⁴⁰`; `CD8A` `p < 10⁻⁵⁰`); and (4) overfitting when multi-feature regularized Cox models are fitted on small public cohorts (13–29 events).

In this study, we establish a fully reproducible, zero-leakage benchmarking protocol anchored to the unmodified official `papaemmelab/ipssm` codebase (`r = 0.9998`, MAE = `0.0008`), audit all 41 IPSS-M variables across eight public MDS datasets, and evaluate prespecified transcriptomic axes alongside rigorous negative controls (AML fixed-weight `LSC17`; generalized aging) using out-of-fold repeated cross-validation, nested Ridge ablation, Decision Curve Analysis, and DerSimonian-Laird random-effects meta-analysis. After strict deduplication, hematopoietic differentiation maturity (`EMK`/`Mature_Myeloid`) achieved zero-heterogeneity IPSS-M-adjusted pooled HR = `0.669` (`p = 0.0053`, `I² = 0%`) for leukemia-free survival and `0.737` (`p = 0.0397`, `I² = 0%`) for overall survival, with 3-cohort Stouffer `Z = +3.001` (`p = 0.0027`, N = 323) and independent 4th-cohort replication in non-overlapping `GSE19429` (`n = 61`, `EMK` HR = `0.414`, `p = 1.09 × 10⁻⁴`). Simultaneously, BMMNC-specific T-cell surveillance (`Z = -2.021`, `p = 0.043`) and lower-risk transposable-element derepression (`TE_LTR` adj-HR = `2.77`, `p = 0.023`) uncovered occult high-risk lower-risk MDS, whereas AML `LSC17` (`p = 0.540`) and multi-feature Ridge models failed to generalize.

All analysis code, audit tables, and plotting pipelines are openly archived on GitHub (`v1.0.0`, https://github.com/shuragc/beyond-ipssm-mds-multiomics) and Zenodo (https://doi.org/10.5281/zenodo.25173254). We confirm that this manuscript is original, has not been published previously, and is not under consideration elsewhere. All authors have approved the manuscript. Funding: Not applicable. Statement on conflict of interest: No conflict of interest was reported.

Thank you very much for considering our work. We look forward to your editorial evaluation.

Sincerely,

**Chao Guo, MD/PhD** *(on behalf of Ya-yue Gao and Zhen-ling Li)*  
Department of Hematology, China-Japan Friendship Hospital, Beijing, China  
Email: guochao@cjfh.org.cn | ORCID: https://orcid.org/0000-0003-3729-4594

---

## Part 2. Alternative Cover Letter Snippet (If Pivoting to *HemaSphere* / *Blood Advances* / *Haematologica* Brief Report / Letter)

> Use this focused clinical-hematology opening paragraph if submitting the concise version (`02_BriefReport_HemaSphere_BloodAdvances.md`):
>
> *"Building directly on the Molecular IPSS (IPSS-M) and recent multi-omic studies in lower-risk MDS (including Rombaut et al., HemaSphere 2025; Gerlevik et al., eLife 2024; and Shiozawa et al., Blood 2017), we submit a concise Brief Report / Letter auditing all 41 official IPSS-M inputs across eight public MDS multi-omic cohorts and reporting a strictly non-overlapping cross-cohort meta-analysis (N = 323–384 unique patients). Our work alerts the hematology community to four high-impact benchmarking pitfalls—including anonymized patient overlap with IPSSMstudy (≥8.5–12.6%), missing-gene IPSS-M baseline instability, and GEO cell-compartment misannotation in GSE220518—while identifying three convergent transcriptomic pillars that unmask occult high-risk trajectories within lower-risk IPSS-M."*

---

## Part 3. TRIPOD+AI (2024) & Open-Science Compliance Self-Audit Checklist

| TRIPOD+AI Domain | Requirement | Status in Present Manuscript | Location |
| :--- | :--- | :---: | :--- |
| **Title & Abstract** | Identify study as validation/benchmarking of multivariable prognostic models; report sample size, events, discrimination & CIs | ✅ Complete | Title, Abstract |
| **Source of Data** | Specify all public accessions, versions, inclusion/exclusion criteria, and pure-MDS vs overlap sub-cohorts | ✅ Complete | Methods 2.1, Table 1 |
| **Data Leakage Control** | Explicitly audit & exclude cross-cohort duplicates (`IPSSMstudy` fingerprint; `GSE58831` ∩ `GSE19429`) | ✅ Complete | Methods 2.2, Fig 1C |
| **Predictor Handling** | Exact `papaemmelab/ipssm` replication (`r = 0.9998`); prespecified external gene sets (zero outcome-driven gene selection); within-fold standardization | ✅ Complete | Methods 2.1, 2.4–2.5 |
| **Missing Data** | Transparent 41-variable completeness matrix; official `best`/`mean`/`worst` IPSS-M sensitivity analysis (no silent 0-imputation) | ✅ Complete | Results 3.1, Table 1, Fig 1A–B |
| **Model Evaluation** | Strictly out-of-fold repeated stratified CV; Harrell C + 95% bootstrap CI; tAUC; IPCW cNRI/IDI; Brier score; Vickers & Elkin DCA; negative controls (`LSC17`, Aging) | ✅ Complete | Methods 2.5, Table 3, Fig 4 |
| **Multi-Cohort Synthesis** | Inverse-variance random-effects meta-analysis ($I^2$, $Q$) for homogeneous HR endpoints; event-weighted Stouffer Z for cross-endpoint synthesis | ✅ Complete | Results 3.3, Table 2, Fig 3 |
| **Power & Limitations** | Candid disclosure of small single-cohort event counts (13–30 events), FDR q ≥ 0.19, ΔC CI crossing zero, and secondary-data scope | ✅ Complete | Abstract, Results 3.3–3.4, Discussion |
| **Open Code & Archiving** | Full reproducible scripts (`01`–`17`), MIT License, `CITATION.cff`, GitHub Release `v1.0.0`, permanent Zenodo DOI | ✅ Complete | Declarations (`10.5281/zenodo.25173254`) |
