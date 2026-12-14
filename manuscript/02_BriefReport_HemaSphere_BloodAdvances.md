# Benchmarking Transcriptomics Beyond IPSS-M in Myelodysplastic Neoplasms: Four Methodological Pitfalls and Cross-Cohort Meta-Analysis of Occult High-Risk Axes

**Article Type:** Letter / Brief Report (~1,350 words, 2 Figures, 1 Table)  
**Target Journals:** *HemaSphere* (Letter / Brief Report) | *Blood Advances* (Brief Report) | *Haematologica* (Letter to the Editor) | *American Journal of Hematology* (Correspondence)

**Authors:** Chao Guo<sup>1,\*</sup>, Ya-yue Gao<sup>1</sup>, Zhen-ling Li<sup>1</sup>  
**Affiliation:** <sup>1</sup> Department of Hematology, China-Japan Friendship Hospital, Beijing, China  
**Corresponding Author:** Chao Guo, MD/PhD (guochao@cjfh.org.cn; ORCID: https://orcid.org/0000-0003-3729-4594)  
**Funding:** Not applicable. | **Conflict of Interest:** No conflict of interest was reported.  
**Code & Archive:** GitHub (`v1.0.0`): https://github.com/shuragc/beyond-ipssm-mds-multiomics | Zenodo DOI: https://doi.org/10.5281/zenodo.25173254

---

## To the Editor / Main Text

The Molecular International Prognostic Scoring System (IPSS-M) has transformed risk stratification in myelodysplastic neoplasms (MDS) by combining blood counts, bone marrow blasts, cytogenetics, and somatic alterations across 31 genes [1]. Yet clinically consequential outcome heterogeneity persists within identical IPSS-M strata—most urgently among lower-risk IPSS-M patients who experience unexpected leukemic progression or early death [2]. Recent transcriptomic and multi-omic studies—including the erythroid/megakaryocytic (EMK) versus immature progenitor (IMP) classification [3], bone marrow multi-omics factor analysis (`MDS_MOFA`) highlighting inflammation and transposable elements (TEs) [4], `TRIAGE-MDS` dual methylome-transcriptome profiling in lower-risk MDS [5], and immune-based risk scores [6]—suggest that RNA-level states add orthogonal prognostic information beyond DNA mutations.

However, translating these discoveries into validated upgrades over official IPSS-M faces under-recognized methodological hazards across public MDS cohorts. Before building a next-generation score, we programmatically audited all 41 official `papaemmelab/ipssm` inputs across eight public MDS datasets (`IPSSMstudy` N = 2,957 [1]; `Shiozawa 2017` BMMNC94 / Full 214 [3, 4]; `Gerstung 2015`/`GSE58831` [7]; `TRIAGE-MDS GSE220518`/`GSE256394` [5]; `Pellagatti 2018`/`GSE114922` [8]; `Pellagatti 2010`/`GSE19429` [9]; `Cabezón 2021`/`GSE152710` [10]), reproducing published `IPSSMstudy` scores to Pearson `r = 0.9998` (MAE = `0.0008`). Our audit uncovered **four critical benchmarking pitfalls** and, after eliminating leakage and enforcing strictly out-of-fold (OOF) validation, revealed **three reproducible transcriptomic pillars** across four non-overlapping MDS cohorts (total N = 384 unique evaluated patients).

### Four Methodological Pitfalls in Public MDS Multi-Omic Benchmarking

1. **Hidden Cross-Cohort Patient Leakage:** Although `IPSSMstudy` anonymizes patient IDs (`E-H-xxxxxx`), clinical-mutational fingerprinting (`Sex`, `Age ±1y`, `HB ±0.15`, `PLT ±1`, `BM_BLAST ±0.5%`, and 5 core genes) locked at least **26/206 (12.6%)** of Shiozawa 2017 (7/91 = 7.7% in BMMNC94, Pavia `E-H-100xxx` block) and **9/106 (8.5%)** of Gerstung 2015 (`E-H-116xxx` block) inside `IPSSMstudy`, alongside **73.0% (116/159)** explicit overlap between `GSE58831` and `GSE19429` (Figure 1A–C). All primary analyses below strictly excluded overlapping patients and evaluated pure-MDS subsets.
2. **Missing High-Weight IPSS-M Inputs Destabilize Baselines:** Only Shiozawa BMMNC94 approached full official IPSS-M coverage (**36/41 fields**, including `MLL_PTD`, `FLT3_ITD`, and `17p_UPD`; median missing-gene score interval width `0.67`). Gerstung 2015 (`29/41` fields across n = 124 sequenced / n = 91 expression-paired) lacked `MLL_PTD` and *TP53* multi-hit allelic resolution (median interval width `1.82`), causing apparent incremental significance of `IFN_AntigenPres` (OS, n = 82) to swing from `p = 0.039` (OOF ΔC = `+0.012`) under `best` imputation to `p = 0.138` (ΔC = `-0.028`) under `worst` imputation (Figure 1B). Public GEO metadata for `GSE114922`, `GSE220518`, and `GSE19429` carried only 1–3/41 IPSS-M variables (although `GSE220518_count_MDS.tar.gz` embedded `meta_MDS.txt` with `RAEB-1` plus 10 myeloid mutations for n = 169 patients).
3. **Repository Compartment Misannotation:** Public GEO sample characteristics for `GSE220518` mislabel samples as `CD34+`, contradicting the published Methods describing bulk BMMNCs [5]. Across 57,773 common Ensembl genes comparing `GSE220518` (n = 192) against true FACS-sorted CD34⁺ RNA-seq (`GSE114922`, n = 90), `CD34` median within-sample rank collapsed from 98.97% to 85.28% (`p = 1.06 × 10⁻⁴⁰`; `PROM1` `p = 2.73 × 10⁻³¹`; `KIT` `p = 3.69 × 10⁻³³`), whereas mature T/NK and granulocytic markers surged (`CD8A` +35.7%, `CD3D` +19.5%, `FCGR3B` +17.4%, `GNLY` +16.9%, all `p < 10⁻⁵⁰`; Figure 2). Uncritically pooling CD34⁺ and BMMNC datasets thus conflates HSPC-intrinsic programs with bone marrow immune composition.
4. **Small-Sample Overfitting and AML-Transfer Failure:** Across strictly non-overlapping pure-MDS subsets (13–29 events), feeding 13–65 prespecified transcriptomic signatures into nested 10 × 5-fold Ridge Cox (`IPSS-M` unpenalized) consistently **degraded OOF C-index** (`-0.0031` to `-0.0149`) and yielded negative IDI (`-0.007` to `-0.043`) and cNRI (`-0.071` to `-0.167`). Equally important, the fixed-weight AML stemness score **`LSC17`** [11] completely failed across every MDS cohort (`Gerstung` LFS `p = 0.578`, OS `p = 0.658`; `GSE220518` `p = 0.755`; pooled Stouffer `p = 0.540`; non-overlapping `GSE19429` C = `0.511`), confirming that de novo AML stemness weights do not transfer to MDS.

### Cross-Cohort Meta-Analysis and Lower-Risk Occult High-Risk Re-Stratification

Anchoring on fixed official IPSS-M and restricting add-ons to single externally prespecified, zero-leakage axes resolved three convergent prognostic pillars across non-overlapping cohorts (**Table 1**, **Figure 3**, **Figure 5**):

1. **Hematopoietic Differentiation Maturity (`EMK`/`Mature_Myeloid` vs `IMP`):** In DerSimonian-Laird random-effects meta-analysis pooling strictly non-overlapping, official IPSS-M-adjusted Cox models across Shiozawa BMMNC and Gerstung CD34⁺, differentiation maturity independently predicted superior **LFS (pooled adj-HR = `0.669`, 95% CI `0.504–0.887`, `p = 0.0053`, `I² = 0.0%`, N = 154, 45 events)** and **OS (pooled adj-HR = `0.737`, 95% CI `0.551–0.986`, `p = 0.0397`, `I² = 0.0%`, N = 165, 47 events)**, while immature shift (`Stem−Myeloid`/`IMP−EMK`) predicted inferior LFS (`pooled adj-HR = 1.585`, `p = 0.0096`, `I² = 0.0%`). Adding `TRIAGE-MDS GSE220518` (n = 169, 30 `MDSp`, adjusted for `RAEB-1` + 10 mutations) yielded 3-cohort event-weighted Stouffer **`Z = +3.001` (`p = 0.0027`, N = 323, 75 events)**. Crucially, in a **4th strictly non-overlapping survival cohort** (`GSE19429 \ GSE58831`, n = 61 valid OS, 24 deaths), `SIG_EMK_Erythroid_Mega` independently predicted OS (`HR = 0.414`, 95% CI `0.265–0.647`, **`p = 1.09 × 10⁻⁴`**, C-index = `0.7256`; `RAEB`-adjusted `HR = 0.490`, `p = 0.0069`). Consistent genotype coupling was confirmed across *SF3B1* (`EMK` higher: `GSE114922` `p = 1.15 × 10⁻⁶`; `GSE220518` `IMP−EMK` `p = 6.67 × 10⁻⁵`) versus *U2AF1*/*SRSF2*/*ASXL1*.
2. **BMMNC-Specific Effector T-Cell Surveillance (`Tcell_Effector_TIS`):** Cytotoxic/effector T-cell enrichment associated with lower progression specifically in unfractionated BMMNC cohorts (`GSE220518` LRT `p = 0.025` vs `RAEB-1`, low-blast subgroup `p = 0.066`; 2-cohort BMMNC Stouffer `Z = -2.021, p = 0.043`), mirroring recent bulk/single-cell immune risk scores [6] while remaining absent in sorted CD34⁺ datasets.
3. **Transposable Element Derepression (`TE_LTR`/`TE_LINE`) in Lower-Risk IPSS-M:** In Shiozawa BMMNC, `TE_LTR_log2` achieved the largest OOF OS gain (`adj-HR = 1.784, p = 0.0219`, OOF C `0.8432 → 0.8774`, ΔBrier = `-0.0097`). Within lower-risk IPSS-M (`Very Low`/`Low`/`Moderate Low`, n = 56, 7 LFS events), `TE_LTR_log2` independently flagged occult high-risk progression (`adj-HR = 2.769, p = 0.0226`; standalone C = `0.7919` vs IPSS-M `0.7168`). Analogously, `EMK` median split stratified Gerstung lower-risk IPSS-M OS (`n = 46`, Log-rank `p = 0.0186`), and combining `IMP` + `T-cell TIS` in `TRIAGE-MDS` lower-risk MDS (`n = 169`) stratified rapid leukemia progression from **8.2% (4/49)** to **18.3% (13/71)** and **26.5% (13/49)** (**`p_trend = 0.0173`**, High vs Low **OR = `4.01`, `p = 0.0307`**). Generalized aging/inflammaging PC1 remained null across cohorts (OS pooled HR = `1.019, p = 0.920`).

### Clinical and Methodological Implications

Although single-cohort OOF ΔC-index point gains (`+0.010` to `+0.040`) and OOF Decision Curve Net Benefit improvements (Shiozawa LFS: 100% of 10%–35% thresholds improved, ΔBrier = `-0.0091`; `GSE220518`: 70% improved, ΔBrier = `-0.0051`) are encouraging, individual 95% bootstrap CIs still cross zero due to low event counts (13–30 events). Thus, **current public MDS transcriptomic datasets are individually underpowered to replace IPSS-M, but collectively pinpoint a parsimonious 3-pillar biological blueprint** (lineage maturity, BMMNC T-cell surveillance, and epigenetic/TE derepression) ready for prospective testing in scaled cohorts (N ≥ 350–500; e.g., full EGA `EGAD00001003891`, EUMDS dual-omic linkage, and clinical RT-qPCR/NanoString panels). All audit pipelines and reproducible code are openly released (`v1.0.0`, Zenodo DOI: `10.5281/zenodo.25173254`).

---

## References (Concise Letter Format)

1. Bernard E, Tuechler H, Greenberg PL, et al. *NEJM Evid*. 2022;1(7):EVIDoa2200008.
2. Sauta E, Robin M, Bersanelli M, et al. *J Clin Oncol*. 2023;41(15):2827–2842.
3. Shiozawa Y, Malcovati L, Gallì A, et al. *Blood*. 2017;130(24):2642–2653.
4. Gerlevik S, Karimi MM, et al. *eLife*. 2024;13:RP97096.
5. Rombaut D, Sandmann S, Tekath T, et al. *HemaSphere*. 2025;9(1):e70073.
6. Sompairac N, Zhang X, Kordasti S, et al. *Blood* / EHA Annual Congress Abstracts. 2024–2025.
7. Gerstung M, Pellagatti A, Malcovati L, et al. *Nat Commun*. 2015;6:5901.
8. Pellagatti A, Armstrong RN, Steeples V, et al. *Blood*. 2018;132(12):1225–1240.
9. Pellagatti A, Cazzola M, Giagounidis A, et al. *Leukemia*. 2010;24(4):756–764.
10. Cabezón M, Malinverni R, Bargay J, et al. *Clin Epigenetics*. 2021;13:9.
11. Ng SWK, Mitchell A, Kennedy JA, et al. *Nature*. 2016;540(7633):433–437.
