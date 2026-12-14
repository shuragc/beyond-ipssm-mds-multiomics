# Auditing and Benchmarking Transcriptomic Risk Stratification Beyond IPSS-M in Myelodysplastic Neoplasms: Four Methodological Pitfalls, Cross-Cohort Meta-Analysis, and an Open Reproducible Framework

**Authors:** Chao Guo<sup>1,\*</sup>, Ya-yue Gao<sup>1</sup>, Zhen-ling Li<sup>1</sup>

**Affiliation:**  
<sup>1</sup> Department of Hematology, China-Japan Friendship Hospital, Beijing, China

**\*Corresponding Author:**  
Chao Guo, MD/PhD  
Department of Hematology, China-Japan Friendship Hospital, Beijing, China  
Email: guochao@cjfh.org.cn  
ORCID: https://orcid.org/0000-0003-3729-4594

**Target Journal:** *Briefings in Bioinformatics* (Problem Solving Protocol / Original Research Article)  
**Code & Archive:** GitHub (`v1.0.0`): https://github.com/shuragc/beyond-ipssm-mds-multiomics | Zenodo Permanent DOI: https://doi.org/10.5281/zenodo.25173254

---

## Abstract

**Background:** The Molecular International Prognostic Scoring System (IPSS-M) integrates blood counts, bone marrow blasts, cytogenetics, and somatic mutations across 31 genes, establishing the contemporary prognostic benchmark for myelodysplastic neoplasms (MDS). Although transcriptomic profiling has been proposed to capture residual biological heterogeneity beyond DNA mutations, rigorous assessment of incremental prognostic utility over official IPSS-M across public multi-omic MDS cohorts remains hampered by undocumented data leakage, missing high-weight molecular fields, sample-compartment confounding, and small-sample overfitting.

**Methods:** We audited 41 official `papaemmelab/ipssm` input variables across eight public MDS cohort resources (total N = 3,914 profiles; `IPSSMstudy`, `Shiozawa 2017`, `Gerstung 2015/GSE58831`, `Pellagatti 2018/GSE114922`, `TRIAGE-MDS GSE220518/GSE256394`, `Pellagatti 2010/GSE19429`, and `Cabezón 2021/GSE152710`). Using clinical-mutational fingerprinting against `IPSSMstudy` (N = 2,957), cross-platform marker rank profiling (57,773 common Ensembl genes), repeated stratified out-of-fold (OOF) cross-validation, nested Ridge Cox benchmarking, DerSimonian-Laird random-effects meta-analysis, event-weighted Stouffer synthesis, and OOF Decision Curve Analysis (DCA), we evaluated prespecified, zero-leakage transcriptomic axes and negative controls (AML fixed-weight `LSC17`; generalized aging/inflammaging) on top of official IPSS-M (`r = 0.9998`, MAE = `0.0008` against published scores).

**Results:** Our audit exposed four critical methodological pitfalls: (1) hidden patient overlap across anonymized cohorts (≥12.6% [26/206] of Shiozawa 2017 and ≥8.5% [9/106] of Gerstung 2015 match `IPSSMstudy`; 73.0% [116/159] of `GSE58831` overlaps `GSE19429`); (2) incomplete IPSS-M baselines (29/41 fields in Gerstung, missing `MLL-PTD` and `TP53` allelic state; median imputation interval width `1.82` vs `0.67` in Shiozawa 36/41), which destabilized apparent incremental significance across best/mean/worst scenarios (`p = 0.039` to `0.138`); (3) severe public metadata misannotation in `GSE220518` (labeled `CD34+` in GEO sample characteristics but proven computationally to be bulk BMMNC: `CD34` median rank shifted `-13.7%`, `p = 1.06 × 10⁻⁴⁰`, while `CD8A` surged `+35.7%`, `p < 10⁻⁵⁰`); and (4) overfitting of multi-feature nested Ridge Cox (13–16 signatures consistently degraded pure-MDS OOF C-index by `-0.003` to `-0.015`). Under strictly non-overlapping, prespecified low-dimensional evaluation, three biological axes converged: (i) hematopoietic differentiation maturity (`Mature_Myeloid`/`EMK`) achieved IPSS-M-adjusted pooled HR = `0.669` (95% CI `0.504–0.887`, `p = 0.0053`, `I² = 0%`) for leukemia-free survival (LFS; N = 154, 45 events) and `0.737` (95% CI `0.551–0.986`, `p = 0.0397`, `I² = 0%`) for overall survival (OS; N = 165, 47 events), with 3-cohort immature-shift Stouffer `Z = +3.001` (`p = 0.0027`, N = 323, 75 events) and independent 4th-cohort OS replication in non-overlapping `GSE19429` (n = 61, 24 deaths; `EMK` HR = `0.414`, `p = 1.09 × 10⁻⁴`, `RAEB`-adjusted HR = `0.490`, `p = 0.0069`, C-index = `0.726`); (ii) BMMNC-specific effector T-cell surveillance (`TIS`) associated with lower progression in both BMMNC cohorts (`Z = -2.021`, `p = 0.043`); and (iii) transposable element derepression (`TE_LTR`) stratified occult high-risk events inside lower-risk IPSS-M (`adj-HR = 2.769`, `p = 0.0226`, standalone C = `0.792` vs IPSS-M `0.717`). Both negative controls remained null across cohorts (AML `LSC17`: Stouffer `p = 0.540`, `GSE19429` C = `0.511`; generalized aging OS pooled HR = `1.019`, `p = 0.920`).

**Conclusions:** Current public MDS multi-omic cohorts are underpowered individually (13–30 events; wide OOF ΔC confidence intervals crossing zero) to establish a standalone replacement for IPSS-M, yet pooling leak-free, compartment-aware evaluations confirms reproducible incremental biology anchored by lineage differentiation, BMMNC T-cell surveillance, and epigenetic/transposable-element derepression. We release a fully reproducible, zero-leakage benchmarking protocol and audit codebase to standardize next-generation multi-omic MDS risk stratification.

---

## Key Points

- **Systematic 41-variable IPSS-M audit & leakage detection:** Cross-cohort clinical-mutational fingerprinting revealed hidden overlap between `IPSSMstudy` (N = 2,957) and major public multi-omic cohorts (≥12.6% in Shiozawa 2017; ≥8.5% in Gerstung 2015), alongside 73.0% overlap between `GSE58831` and `GSE19429` and a pervasive GEO compartment misannotation in `GSE220518` (`CD34+` vs true BMMNC, `p < 10⁻⁴⁰`).
- **Fair baseline & parsimony guardrails:** Missing high-weight IPSS-M inputs (`MLL-PTD`, `TP53` multi-hit state) induce up to `1.82`-point baseline score uncertainty and spurious incremental gains, while multi-feature nested Ridge Cox (13–65 signatures) consistently degrades pure-MDS out-of-fold C-index (`-0.003` to `-0.015`) compared with single prespecified biological axes.
- **Cross-cohort meta-analytic validation of three biological axes:** After strict deduplication and official IPSS-M adjustment, hematopoietic differentiation maturity (`EMK`/`Mature_Myeloid`) reached pooled HR = `0.669` (`p = 0.0053`, `I² = 0%`) for LFS and `0.737` (`p = 0.0397`, `I² = 0%`) for OS, replicated in a 4th non-overlapping cohort (`GSE19429` n = 61; `EMK` HR = `0.414`, `p = 1.09 × 10⁻⁴`), complemented by BMMNC-specific T-cell surveillance (`Z = -2.021`) and lower-risk transposable-element derepression (`TE_LTR` adj-HR = `2.77`).
- **Null negative controls & open benchmark suite:** Fixed-weight AML `LSC17` (`p = 0.540` pooled; C = `0.511` in `GSE19429`) and generalized aging/inflammaging (`OS` pooled HR = `1.019`, `p = 0.920`) failed to improve MDS risk stratification. All scripts, audit matrices, and validation pipelines are openly archived (GitHub `v1.0.0`; Zenodo DOI `10.5281/zenodo.25173254`).

**Keywords:** myelodysplastic neoplasms; IPSS-M; risk stratification; transcriptomics; multi-omics; benchmarking; data leakage; meta-analysis

---

## 1. Introduction

Myelodysplastic neoplasms (MDS) encompass a heterogeneous spectrum of clonal hematopoietic stem cell disorders characterized by ineffective hematopoiesis, cytopenias, and variable risk of progression to secondary acute myeloid leukemia (AML) [1]. In 2022, the International Working Group for Prognosis in MDS (IWG-PM) introduced the Molecular International Prognostic Scoring System (IPSS-M), integrating hemoglobin, platelets, bone marrow blast percentage, Revised IPSS (IPSS-R) cytogenetic risk, and somatic alterations across 31 recurrent myeloid driver genes—including multi-hit *TP53* allelic state and *KMT2A* (*MLL*) partial tandem duplications (*MLL*-PTD)—derived from 2,957 patients and validated in 754 Japanese patients [2]. IPSS-M reclassifies nearly half of patients compared with IPSS-R and has rapidly become the clinical standard for prognostication and allogeneic hematopoietic cell transplantation (allo-HCT) decision-making [2, 3].

Despite this milestone, substantial clinical heterogeneity persists within identical IPSS-M strata—most notably among lower-risk IPSS-M patients (Very Low, Low, and Moderate Low) who nonetheless suffer early leukemic progression or premature death [3, 4]. Because targeted DNA sequencing captures static clonal architecture rather than functional cellular state, transcriptional, epigenetic, and bone marrow microenvironmental profiling have emerged as promising modalities "beyond IPSS-M" [5–8]. Seminal studies have highlighted erythroid/megakaryocytic (EMK) versus immature progenitor (IMP) transcriptional programs [6], bone marrow immune dysregulation and retrotransposon derepression [7, 9], and DNA methylation clusters defining poor-prognosis lower-risk MDS [8].

However, translating multi-omic discoveries into rigorously validated incremental upgrades over IPSS-M faces a severe methodological bottleneck. First, public MDS transcriptomic cohorts with paired clinical, cytogenetic, mutational, and survival annotations are scarce and small (typically n = 80–200), whereas IPSS-M was calibrated on nearly 3,000 patients and already achieves a concordance index (C-index) of ~0.74–0.85 [2]. Second, because the IWG-PM consortium pooled 24 major European and North American centers (including Pavia, Düsseldorf, Oxford, Karolinska, and Memorial Sloan Kettering), publicly deposited transcriptomic cohorts frequently share anonymized patients with `IPSSMstudy`, creating silent cross-cohort data leakage if naively treated as independent validation sets. Third, older targeted panels routinely omit high-weight IPSS-M parameters (*MLL*-PTD, *TP53* variant allele frequency [VAF] and 17p copy-neutral loss of heterozygosity [cnLOH]), risking artificial deflation of the IPSS-M benchmark. Fourth, public repository metadata errors and unstratified pooling of sorted CD34⁺ hematopoietic stem/progenitor cells (HSPCs) with bulk bone marrow mononuclear cells (BMMNCs) can confound cell-intrinsic programs with immune microenvironment signals.

To address these foundational gaps before attempting large-scale score replacement, we conducted a comprehensive, leak-free methodological audit and cross-cohort benchmarking study across eight public MDS datasets. Specifically, we (1) quantitatively audited all 41 official `papaemmelab/ipssm` input fields and exposed four high-impact methodological pitfalls; (2) benchmarked strictly prespecified, zero-leakage transcriptomic axes and biological negative controls using out-of-fold (OOF) repeated cross-validation, nested Ridge Cox regression, and Decision Curve Analysis (DCA); and (3) synthesized strictly non-overlapping effect sizes via random-effects meta-analysis and four-cohort cross-platform replication.

---

## 2. Materials and Methods

### 2.1 Public MDS Cohort Inventory and 41-Variable Official IPSS-M Field Audit

We systematically retrieved and programmatically audited eight public MDS cohort resources representing the complete landscape of openly accessible clinical-genomic-transcriptomic/epigenomic MDS datasets:
1. **`IPSSMstudy` Benchmark (N = 2,957):** Official IPSS-M derivation cohort (`papaemmelab/IPSSMstudy`: `df_clinical.tsv`, `df_mut.tsv`, `df_cna.tsv`, `maf.tsv`) alongside official R package source (`papaemmelab/ipssm`) [2].
2. **Shiozawa 2017 BMMNC94 Open Multi-Omic Subset (n = 94; Full clinical n = 214):** Pavia/Ogawa cohort clinical, genotype/CNA/17p-UPD, 65 precomputed biological RNA-seq pathway/deconvolution scores, and 67 transposable element (TE) abundance features (`Karimi-Lab/MDS_MOFA` companion to Shiozawa et al., *Blood* 2017 [6] and Gerlevik et al., *eLife* 2024 [7]; raw RNA-seq under controlled EGA accession `EGAD00001003891`).
3. **Gerstung 2015 × Pellagatti 2010 CD34⁺ Cohort (`GSE58831` / `GSE19429`; n = 159 microarray, n = 124 sequenced, n = 91 exact expression-mutation paired):** Affymetrix U133 Plus 2.0 CD34⁺ expression paired with 43-gene targeted sequencing, ISCN karyotypes, and OS/AML progression from Europe PMC supplementary table `ncomms6901-s2.xlsx` [5] and `GSE19429_exprs.rds`.
4. **TRIAGE-MDS / MDS-RIGHT Lower-Risk MDS Cohort (`GSE220518` RNA-seq n = 185 LR-MDS + 6 controls; `GSE256394` EPIC 850K methylation n = 175 LR-MDS + 7 controls; n = 127 exact UPN-paired):** Public raw count matrix (`GSE220518_count_MDS.tar.gz`) containing 10-gene somatic mutation annotations (`SF3B1`, `SRSF2`, `U2AF1`, `TET2`, `DNMT3A`, `ASXL1`, `RUNX1`, `IDH1`, `IDH2`, `EZH2`), WHO diagnosis (`RAEB-1` vs non-RAEB-1), and binary rapid leukemic progression status (`MDSp`, n = 30 vs stable `MDS`, n = 139 among n = 169 with complete annotations) [8].
5. **Pellagatti 2018 CD34⁺ RNA-seq Cohort (`GSE114922`, n = 82 MDS + 8 healthy controls):** Public TPM matrix (`GSE114922_TPM_table.txt.gz`) with splicing-factor mutation annotations (`SF3B1`, `SRSF2`, `U2AF1`, `ZRSR2`) [10].
6. **Pellagatti 2010 `GSE19429` Non-Overlapping CD34⁺ Survival Cohort (total n = 183; strictly non-overlapping with `GSE58831`: n = 67, of which n = 61 have valid OS follow-up and 24 deaths):** Independent CD34⁺ microarray survival replication set after removing all 116 patients duplicated in `GSE58831` [11].
7. **Cabezón 2021 High-Risk MDS/sAML Methylation Cohort (`GSE152710`, n = 73 baseline):** Audited for IPSS-M field completeness [12].

Each cohort was programmatically scored against the exact 41 input variables required by `papaemmelab/ipssm` (`R/IPSSMread.R`, `R/IPSSMprocess.R`, `R/IPSSMmain.R`): 3 clinical continuous variables (`HB`, `PLT`, `BM_BLAST`), 5 cytogenetic features (`CYTO_IPSSR`, `del5q`, `del7_7q`, `del17_17p`, `complex`), 3 *TP53* allelic-state variables (`TP53mut`, `TP53maxvaf`, `TP53loh`), 15 main-effect genes (including `MLL_PTD` and `FLT3`), and 15 residual genes (`BCOR`, `BCORL1`, `CEBPA`, `ETNK1`, `GATA2`, `GNB1`, `IDH1`, `NF1`, `PHF6`, `PPM1D`, `PRPF8`, `PTPN11`, `SETBP1`, `STAG2`, `WT1`). Official IPSS-M scores (`IPSSMscore_mean`, `IPSSMscore_best`, `IPSSMscore_worst`) were computed using the unmodified official `ipssm` R source code and verified directly against published `IPSSMstudy` reference scores (`N = 2,701` complete pairs: Pearson `r = 0.999756`, MAE = `0.0008`, `99.89%` within `≤0.05`).

### 2.2 Cross-Cohort Overlap Auditing and Deduplication

To prevent silent training-validation leakage against `IPSSMstudy` (whose patient identifiers are anonymized as `E-H-xxxxxx`), we implemented deterministic clinical-mutational fingerprinting matching `Sex` (exact), `Age` (±1 year), `HB` (±0.15 g/dL), `PLT` (±1 ×10⁹/L), `BM_BLAST` (±0.5%), and exact concordance across five core mutated genes (`SF3B1`, `SRSF2`, `ASXL1`, `TET2`, `TP53`). Explicit ID cross-checks were additionally performed between `GSE58831`, `GSE19429`, and Papaemmanuil et al. (*Blood* 2013). All primary incremental modeling and meta-analyses strictly excluded every flagged overlapping patient, and pure-MDS sensitivity analyses excluded non-MDS overlap entities (`CMML`, `AML-MDS`, `RARS-T`).

### 2.3 Computational Verification of Cell-Compartment Provenance

During metadata auditing, we noticed that `GSE220518` GSM sample characteristics labeled samples as `CD34+`, contradicting the published Methods describing unfractionated BMMNCs [8]. To resolve this computationally without relying on text metadata, we intersected 57,773 shared Ensembl gene identifiers between `GSE220518` (n = 192; `log2(CPM+1)`) and true FACS-sorted CD34⁺ RNA-seq (`GSE114922`, n = 90; `log2(TPM+1)`), computed scale-invariant within-sample rank percentiles (0–100%), and compared 16 canonical lineage markers spanning HSPC (`CD34`, `HLF`, `AVP`, `MECOM`, `MLLT3`, `PROM1`, `KIT`), mature T/NK (`CD3D`, `CD3E`, `CD8A`, `NKG7`, `GNLY`), and mature myeloid/granulocyte (`LYZ`, `S100A8`, `S100A9`, `FCGR3B`) compartments via two-sided Wilcoxon rank-sum tests.

### 2.4 Prespecified Zero-Leakage Transcriptomic Axes and Biological Negative Controls

To eliminate feature-selection optimism, all transcriptomic axes were strictly prespecified from external literature without fitting gene weights on any MDS outcome:
- **Pillar 1 — Hematopoietic Differentiation Maturity (`EMK`/`Mature_Myeloid` vs `IMP`/`Stem`):** Sample-wise rank-based scores (`singscore`-like, zero cross-sample leakage) for curated 20-gene erythroid/megakaryocytic (`SIG_EMK_Erythroid_Mega`: *GATA1, KLF1, EPOR, HBB, HBA1/2, GYPA/B, ALAS2, PF4, PPBP, ITGA2B, MPL*, etc.) and 22-gene immature stem/progenitor (`SIG_IMP_Immature_Stem`: *CD34, HLF, MECOM, HOXA9/10, MEIS1, PROM1, MLLT3, ERG, FLT3, KIT, AVP*, etc.) modules [6], plus composite `SIG_IMP_minus_EMK`; in Shiozawa BMMNC94, aligned unsupervised domain aggregates (`DOM_Mature_Myeloid`, `DOM_Stem_Progenitor`, `DOM_Stem_minus_Myeloid`).
- **Pillar 2 — Bone Marrow Effector T-Cell Surveillance (BMMNC-specific):** Literature-curated cytotoxic/effector T-cell inflammation signature (`SIG_Tcell_Effector_TIS` / `DOM_Tcell_Effector_TIS`) and checkpoint/exhaustion panel (`SIG_Immune_Checkpoint_Exhaust`) [7, 9].
- **Pillar 3 — Epigenetic / Transposable Element (TE) Derepression:** Class-level `log2(1+x)` endogenous retroviral/retrotransposon expression (`TE_LTR_log2`, `TE_LINE_log2`) in Shiozawa BMMNC94 [7], plus prespecified HUSH-complex silencing, PRC2 core, and viral-mimicry dsRNA transcriptional probes in `GSE220518`.
- **Prespecified Negative Controls:** (i) Fixed-weight 17-gene AML leukemic stemness score (`SIG_LSC17_fixed`) using exact published regression coefficients from Ng et al. (*Nature* 2016) [13]; and (ii) generalized aging/inflammaging composite (`DOM_Aging_Inflam_PC1` / `DOM_Karimi_Aging_PC1`).

### 2.5 Out-of-Fold Incremental Modeling, Meta-Analysis, and Decision Curve Analysis

For survival endpoints (LFS and OS in Shiozawa and Gerstung), baseline Cox models contained only `IPSSMscore_mean` (unpenalized), and incremental models added one standardized prespecified axis (`IPSSMscore_mean + axis`), evaluated via likelihood-ratio test (LRT), Benjamini-Hochberg FDR, and **20 × 5-fold repeated stratified cross-validation** with within-fold standardization to obtain strictly out-of-fold (OOF) linear predictors and 2-/3-year Breslow event probabilities. We quantified OOF Harrell's C-index, ΔC-index with 400-replicate paired bootstrap 95% confidence intervals (CIs), time-dependent AUC (`timeROC`), IPCW continuous net reclassification improvement (cNRI), integrated discrimination improvement (IDI), and IPCW Brier score. To test high-dimensional regularization directly (Trap 3), we ran nested 10 × 5-fold Ridge Cox (`glmnet`, `alpha = 0`, `penalty.factor = 0` for IPSS-M and `1` for 13–65 transcriptomic features). For `GSE220518` (n = 169, 30 `MDSp`), we built a fair clinical-genetic baseline (`RAEB-1` unpenalized + Ridge-penalized 10-gene mutation panel via inner 5-fold CV) and evaluated incremental OOF ROC-AUC, cNRI, IDI, and Brier score.

For cross-cohort statistical synthesis, exact IPSS-M-adjusted log-hazard ratios and standard errors from strictly non-overlapping Shiozawa BMMNC and Gerstung CD34⁺ cohorts were pooled via **DerSimonian-Laird inverse-variance random-effects meta-analysis** (reporting pooled HR, 95% CI, $z$, $p$, Cochran's $Q$, and $I^2$). Across heterogeneous endpoints (time-to-event HR + binary rapid-progression OR in `GSE220518`), directional Z-scores were combined via **event-weighted Stouffer meta-analysis** ($w_i = \sqrt{\text{events}_i}$). Clinical utility was evaluated using strictly OOF **Vickers & Elkin Decision Curve Analysis (DCA)** across 5%–45% decision thresholds (3-year Kaplan-Meier/IPCW survival Net Benefit for Shiozawa and Gerstung; binary Net Benefit for `GSE220518`). All analyses were executed in Python 3.12 (standard library) and R 4.6.2 (`survival`, `glmnet`, `timeROC`, `data.table`, `ggplot2`, `patchwork`).

---

## 3. Results

### 3.1 Pitfalls 1 & 2: Incomplete IPSS-M Baselines, Missing-Gene Instability, and Hidden Cross-Cohort Overlap

Programmatic auditing of all 41 official `papaemmelab/ipssm` inputs revealed stark heterogeneity across public MDS cohorts (**Table 1**, **Figure 1A**). Outside `IPSSMstudy` (41/41 complete), only **Shiozawa BMMNC94** approached full IPSS-M readiness (**36/41 complete + 1 partial**: 3/3 clinical, 4/5 cytogenetics, 15/15 main-effect genes including `MLL_PTD` and `FLT3_ITD`, 12/15 residual genes, and `17p_UPD`/`17p_Deletion` enabling `TP53loh` assignment; missing only `TP53maxvaf`, explicit `complex` karyotype flag, and 3 rare residual genes `BCORL1`/`ETNK1`/`GNB1`). **Gerstung 2015 (`GSE58831`)** provided **29/41 complete + 3 derivable** fields across only 124 sequenced patients (not 159 microarray profiles; n = 91 exact expression-paired), critically lacking `MLL_PTD` (official IPSS-M $\beta = 0.798$) and *TP53* multi-hit allelic resolution ($\beta = 1.180$). Public GEO metadata for `GSE114922`, `GSE220518`/`GSE256394`, `GSE19429`, and `GSE152710` contained only 0–3/41 official IPSS-M fields (though parsing `GSE220518_count_MDS.tar.gz` uncovered `meta_MDS.txt` providing `RAEB-1` plus 10 recurrent myeloid mutations for n = 169 patients).

Incomplete IPSS-M inputs directly destabilized incremental benchmarking (**Figure 1B**). In Gerstung (29/41 fields), the official missing-gene uncertainty interval (`IPSSMscore_worst − IPSSMscore_best`) had a median width of **1.82 points**, causing the apparent incremental benefit of `SIG_IFN_AntigenPres` (OS, n = 82) to swing dramatically from nominal significance under the `best` scenario (LRT `p = 0.0386`, OOF ΔC = `+0.0123`) to `mean` (`p = 0.0713`, ΔC = `+0.0067`) and complete collapse under `worst` (`p = 0.138`, ΔC = `-0.0279`). Conversely, in Shiozawa BMMNC94 (36/41 fields; median interval width **0.67 points**), `DOM_Mature_Myeloid` retained stable OOF ΔC (`+0.0101` to `+0.0152`) and 2-year cNRI (`+0.939` to `+0.994`) across all three imputation bounds.

Furthermore, explicit ID and anonymized fingerprint auditing uncovered substantial cross-cohort patient overlap (**Figure 1C**): **73.0% (116/159)** of `GSE58831` overlapped `GSE19429`, and **100% (124/124)** of sequenced `GSE58831` samples originated from Papaemmanuil et al. (2013). Against anonymized `IPSSMstudy` (`E-H-xxxxxx`), strict clinical-mutational fingerprinting locked at least **26/206 (12.6%)** patients in Shiozawa 2017 (7/91 = 7.7% in BMMNC94, clustered in the `E-H-100xxx` Pavia block) and **9/106 (8.5%)** in Gerstung 2015 (`E-H-116xxx` block). Ablation comparing naive full cohorts versus strictly non-overlapping pure-MDS subsets demonstrated bidirectional distortion: excluding overlapping and non-MDS cases sharpened pure-MDS signal for `SIG_EMK_Erythroid_Mega` in Gerstung LFS (`adj-HR` `0.816 [p = 0.278]` → `0.696 [p = 0.0487]`, apparent ΔC `+0.0188` → `+0.0387`) and `TE_LTR_log2` in Shiozawa OS (`adj-HR` `1.692` → `1.897`, apparent ΔC `+0.0339` → `+0.0741`).

### 3.2 Pitfall 4: Computational Proof of GEO Compartment Misannotation and Genotype Coupling

Across 57,773 shared Ensembl genes, sample-level rank profiling cleanly separated `GSE220518` (n = 192, labeled `CD34+` in GEO GSM characteristics) from true FACS-sorted CD34⁺ RNA-seq (`GSE114922`, n = 90) (**Figure 2A–B**). Canonical HSPC markers collapsed in `GSE220518` relative to `GSE114922`: `CD34` median within-sample rank dropped from **98.97%** (`log2TPM = 7.99`) to **85.28%** (`log2CPM = 3.57`, Δ = `-13.69%`, Wilcoxon `p = 1.06 × 10⁻⁴⁰`), `PROM1` from **93.38%** to **82.11%** (`p = 2.73 × 10⁻³¹`), and `KIT` from **96.83%** to **90.91%** (`p = 3.69 × 10⁻³³`). Conversely, mature T/NK and granulocytic markers surged in `GSE220518`: `CD8A` jumped from **54.22%** (`log2TPM = 0.08`, virtually undetectable) to **89.91%** (`log2CPM = 4.72`, Δ = `+35.69%`, `p < 10⁻⁵⁰`), accompanied by massive enrichments in `CD3D` (`+19.53%`), `FCGR3B` (`+17.42%`), `GNLY` (`+16.94%`), `CD3E` (`+13.74%`), and `S100A8`/`S100A9`/`LYZ` (all `99.98th–99.99th` percentile, `p < 10⁻⁵⁰`). This confirms computationally that `GSE220518` is an unfractionated BMMNC cohort and explains why microenvironmental T-cell signatures operate exclusively in `GSE220518` and `Shiozawa BMMNC`, never in sorted CD34⁺ cohorts.

Biological genotype-to-transcriptome coupling confirmed cross-platform fidelity of our prespecified signatures (**Figure 2C**): *SF3B1* mutations strongly elevated erythroid/megakaryocytic maturity (`EMK`) and reduced `IMP − EMK` in both `GSE114922` CD34⁺ (`EMK` `p = 1.15 × 10⁻⁶`, `IMP − EMK` `p = 2.80 × 10⁻⁴`) and `GSE220518` BMMNC (`EMK` `p = 0.0156`, `IMP − EMK` `p = 6.67 × 10⁻⁵`). Conversely, adverse genotypes (`SRSF2` `EMK` `p = 0.049`, `U2AF1` `EMK` `p = 8.42 × 10⁻⁴`, `ASXL1` `IMP` `p = 0.0208`) and `RAEB-1` (`IMP − EMK` `p = 0.0051`, `Tcell_TIS` `p = 0.0146`) shifted consistently toward immature stemness and effector T-cell depletion.

### 3.3 Cross-Cohort Meta-Analysis and Four-Cohort Replication of Three Biological Pillars

Baseline official IPSS-M achieved strong discrimination across strictly non-overlapping cohorts: Shiozawa BMMNC LFS C-index = `0.8316` (pure MDS `0.7493`), OS `0.8534` (pure MDS `0.7469`); Gerstung CD34⁺ pure-MDS LFS `0.7029`, OS `0.6952` (non-ov all `0.7257`). Within individual cohorts, event counts were small (13–29 events), yielding nominal LRT significance (`p = 0.022–0.049`) that did not survive single-cohort BH-FDR (`q ≥ 0.19`).

Crucially, however, **DerSimonian-Laird random-effects meta-analysis** pooling strictly non-overlapping, official IPSS-M-adjusted Cox models across Shiozawa BMMNC and Gerstung CD34⁺ demonstrated robust, zero-heterogeneity convergence (**Table 2**, **Figure 3A**):
- **Pillar 1A — Differentiation Maturity (`Mature_Myeloid` / `EMK`, protective):** Pooled IPSS-M-adjusted **LFS HR = `0.669`** (95% CI `0.504–0.887`, `z = -2.789`, **`p = 0.0053`**, `I² = 0.0%`, `Q = 0.144`, N = 154, 45 events) and **OS HR = `0.737`** (95% CI `0.551–0.986`, `z = -2.056`, **`p = 0.0397`**, `I² = 0.0%`, N = 165, 47 events).
- **Pillar 1B — Immature Progenitor Shift (`Stem − Myeloid` / `IMP − EMK`, adverse):** Pooled IPSS-M-adjusted **LFS HR = `1.585`** (95% CI `1.119–2.247`, `z = +2.590`, **`p = 0.0096`**, `I² = 0.0%`) and OS HR = `1.373` (95% CI `0.983–1.919`, `p = 0.063`, `I² = 0.0%`). Expanding to three non-overlapping cohorts by adding `TRIAGE-MDS GSE220518` (n = 169, 30 `MDSp`, adjusted for `RAEB-1` + 10 mutations) yielded event-weighted Stouffer **`Z = +3.001` (`p = 0.0027`, N = 323, 75 events)** (**Figure 3C**).
- **4th Independent Survival Replication (`GSE19429 \ GSE58831`, n = 61 valid OS, 24 deaths):** In the strictly non-overlapping `GSE19429` CD34⁺ subset completely excluded from `GSE58831`, `SIG_EMK_Erythroid_Mega` independently predicted superior OS (**univariate HR = `0.414`**, 95% CI `0.265–0.647`, **`p = 1.09 × 10⁻⁴`**, C-index = **`0.7256`**; **`RAEB`-adjusted HR = `0.490`, `p = 0.0069`**), and `SIG_IMP_minus_EMK` predicted adverse OS (`HR = 1.613`, `p = 0.0396`) (**Figure 3B**).
- **Pillar 2 — BMMNC Effector T-Cell Surveillance (`Tcell_Effector_TIS`):** Protective in both BMMNC cohorts (`GSE220518` LRT `p = 0.0250` vs `RAEB-1`, low-blast sensitivity n = 134 `adj-OR = 0.614, p = 0.066`; Shiozawa `HR = 0.76–0.80`; 2-cohort BMMNC Stouffer `Z = -2.021, p = 0.043` vs `RAEB-1` and `Z = -1.628, p = 0.104` vs 10 mutations).
- **Pillar 3 — Transposable Element Derepression (`TE_LTR` / `TE_LINE`, RNA-seq specific):** Strongest IPSS-M-adjusted OS signal in Shiozawa (`TE_LTR_log2` adj-HR = `1.784`, LRT `p = 0.0219`, OOF ΔC = `+0.0341`; pure-MDS adj-HR = `1.897`, `p = 0.0286`; `TE_LINE_log2` adj-HR = `1.684`, `p = 0.0355`, 3-year cNRI = `+0.580`). Prespecified coding-gene epigenetic probes (`HUSH`/`PRC2`/`ViralMimicry`) in `GSE220518` showed no independent progression signal (`LRT p = 0.20–0.48`), underscoring that direct repeat-element quantification or DNA methylomics is required to capture Pillar 3.
- **Biological Negative Controls Confirmed Null:** Fixed-weight AML **`LSC17`** showed zero prognostic utility across every MDS cohort (`Gerstung` LFS `p = 0.578`, OS `p = 0.658`; `GSE220518` `p = 0.755`; 2-cohort Stouffer `Z = +0.612, p = 0.540`; 4th-cohort `GSE19429` OS HR = `1.093, p = 0.684`, C = `0.5113`). Generalized **aging/inflammaging PC1** was equally null on pooled meta-analysis (LFS HR = `0.821, p = 0.342`; OS HR = `1.019, p = 0.920`, `I² = 0%`).

### 3.4 Pitfall 3: Multi-Feature Nested Ridge Degradation vs Single-Axis OOF Benchmarking and Decision Curve Analysis

In strictly out-of-fold validation (**Table 3**, **Figure 4A**), adding a single prespecified biological axis produced consistent positive OOF discrimination point gains across all three multi-omic cohorts (`Shiozawa` OS `+ TE_LTR`: `0.8432 → 0.8774`, ΔC = `+0.0341`; `Shiozawa` LFS `+ Mature_Myeloid`: `0.8232 → 0.8333`, ΔC = `+0.0101`, 2-year cNRI = `+0.939`; `Gerstung` pure-MDS LFS `+ EMK`: `0.6946 → 0.7176`, ΔC = `+0.0230`, 2-year cNRI = `+0.671`; `TRIAGE-MDS` `+ IMP_Stem`: OOF AUC `0.6367 → 0.6763`, ΔAUC = `+0.0396`, cNRI = `+0.475`), although all individual 95% bootstrap CIs crossed zero due to low event counts. By contrast, feeding 13–65 transcriptomic features into nested 10 × 5-fold Ridge Cox **degraded OOF C-index across every pure-MDS evaluation** (`Shiozawa` pure-MDS LFS: `-0.0149`; `Gerstung` pure-MDS OS: `-0.0129`, LFS: `-0.0031`) and produced universally negative IDI (`-0.007` to `-0.043`) and cNRI (`-0.051` to `-0.167`).

Out-of-fold Decision Curve Analysis (DCA) across clinically actionable 10%–35% risk thresholds (**Figure 4B**) demonstrated positive net benefit gains and lower Brier errors in complete-baseline RNA-seq cohorts: `Shiozawa` LFS (`IPSS-M + Mature_Myeloid`) improved Net Benefit at **100% of thresholds** (`mean ΔNB = +0.0214`, `Brier 0.0982 → 0.0891`), `Shiozawa` OS (`+ TE_LTR`) lowered Brier error (`0.1069 → 0.0972`), and `TRIAGE-MDS` (`Fair Base + IMP_Stem`) improved Net Benefit at **70% of thresholds** (`mean ΔNB = +0.0028`, `Brier 0.1387 → 0.1336`). Notably, in `Gerstung` LFS (incomplete 29/41 IPSS-M baseline), `+ EMK` improved rank ordering (`ΔC = +0.023`) while slightly increasing 3-year Brier error (`0.1922 → 0.2063`, `mean ΔNB = -0.0109`), illustrating that calibration and DCA must be audited alongside C-index in small-sample incremental models.

### 3.5 Clinical Spotlight: Re-Stratifying Occult High-Risk Patients Within Lower-Risk MDS

Across all three cohorts, prespecified transcriptomic axes specifically unmasked occult high-risk trajectories inside lower-risk strata (**Figure 5**):
- In **Shiozawa non-overlapping lower-risk IPSS-M** (`Very Low`/`Low`/`Moderate Low`, n = 56, 7 LFS events), continuous `TE_LTR_log2` remained strongly prognostic after adjusting for IPSS-M (`adj-HR = 2.769`, `p = 0.0226`; univariate `HR = 3.570`, `p = 0.0040`), achieving standalone C-index = **`0.7919`** versus **`0.7168`** for IPSS-M alone (**Figure 5A**).
- In **Gerstung non-overlapping lower-risk IPSS-M** (n = 46, 14 deaths), splitting at the `SIG_EMK_Erythroid_Mega` median separated occult immature-skewed patients with significantly inferior OS (**Log-rank `p = 0.0186`**) (**Figure 5B**).
- In **TRIAGE-MDS lower-risk MDS** (`GSE220518`, n = 169, 30 `MDSp`), combining the two BMMNC axes (`IMP` × `Tcell_Effector_TIS`) generated a **>3.2-fold progressive risk gradient**: rapid leukemia progression rose from **8.2% (4/49)** in `Low IMP + High T-cell TIS` to **18.3% (13/71)** in intermediate cases and **26.5% (13/49)** in `High IMP + Low T-cell TIS` (**Cochran-Armitage `p_trend = 0.0173`**, High vs Low Fisher **OR = `4.01`, `p = 0.0307`**) (**Figure 5C**).

---

## 4. Discussion

Developing multi-omic risk models "beyond IPSS-M" is a central priority in myeloid hematology, yet our systematic audit demonstrates that naïve secondary modeling on currently available public MDS datasets is fraught with silent pitfalls that can inflate apparent gains or obscure true biology. By auditing all 41 official IPSS-M variables, fingerprinting anonymized cohorts, verifying sample compartments directly from expression ranks, enforcing strict out-of-fold evaluation, and conducting cross-cohort random-effects meta-analysis, our study delivers both a **methodological protocol for the bioinformatics community** and a **prioritized biological roadmap** for next-generation MDS prognostication.

### Positioning Relative to Contemporary Multi-Omic MDS Studies

**Table 4** contextualizes our framework alongside foundational and recent MDS multi-omic studies [2, 5–9]. Whereas Gerstung et al. (2015) [5] and Shiozawa et al. (2017) [6] predated IPSS-M, and Gerlevik et al. (*eLife* 2024, `MDS_MOFA`) [7] and Rombaut et al. (*HemaSphere* 2025, `TRIAGE-MDS`) [8] focused on unsupervised latent factor discovery or methylation clustering within individual cohorts, our work provides four distinct methodological advances: (1) exact anchoring to unmodified official `papaemmelab/ipssm` weights (`r = 0.9998`) with transparent missing-gene uncertainty bounds; (2) explicit detection and removal of anonymized patient overlap with `IPSSMstudy` and explicit overlap between `GSE58831` and `GSE19429`; (3) computational resolution of the `GSE220518` compartment misannotation, explaining why effector T-cell surveillance (aligning with recent ASH/EHA immune risk score reports by Sompairac & Kordasti [9]) replicates exclusively in BMMNCs while differentiation maturity (`EMK`/`IMP`) generalizes across both CD34⁺ and BMMNC compartments; and (4) empirical proof that AML `LSC17` fails universally in MDS and that multi-feature Ridge overfitting degrades pure-MDS performance at n < 100.

### Statistical Power Ceiling and Actionable 6-Point Protocol for Future Studies

A candid conclusion of our benchmark is that **no currently open public MDS transcriptomic cohort possesses sufficient event power (13–30 events per cohort) to support de novo re-estimation of an IPSS-M replacement score**—evidenced by wide OOF ΔC bootstrap CIs crossing zero even where random-effects meta-analysis reaches `p = 0.0053`. Consequently, we recommend a **6-point methodological standard** for all future multi-omic MDS prognostication studies:
1. **Report all 41 official IPSS-M variable completeness rates** and `best`/`mean`/`worst` sensitivity bounds rather than silently imputing missing `MLL-PTD` or `TP53` allelic states as wild-type.
2. **Audit anonymized cross-cohort patient overlap** against `IPSSMstudy` (and between `GSE58831`/`GSE19429`) via clinical-mutational fingerprinting before claiming external validation.
3. **Verify sample compartment computationally** (HSPC vs mature myeloid/T-cell rank markers) rather than trusting repository text metadata, and never pool CD34⁺ and BMMNC cohorts blindly.
4. **Anchor on fixed official IPSS-M weights and restrict incremental add-ons to 1–2 prespecified low-dimensional biological axes** until cohort event counts exceed 100–150.
5. **Include domain-specific negative controls** (e.g., AML `LSC17`) alongside out-of-fold calibration, Brier score, and Decision Curve Analysis (not C-index alone).
6. **Prioritize scaled multi-modal validation cohorts (N ≥ 350–500)** via controlled-access full-cohort RNA-seq (`EGA EGAD00001003891`, n = 214), harmonized EUMDS dual-omic linkage (`GSE220518`/`GSE256394`), emerging open WGS+WTS resources (`ASHOP`), prospective multi-modal digital histopathology + WGS cohorts (`dbGaP phs002714/phs004357` for eligible institutions), or prospective institutional cohorts testing parsimonious RT-qPCR/NanoString assays of our three converged axes.

### Limitations

Several limitations merit explicit acknowledgment. First, our study is a secondary bioinformatics audit of public cohorts without newly sequenced institutional patients. Second, `GSE220518` lacked public time-to-event OS/LFS and full 31-gene IPSS-M inputs, restricting evaluation to a Ridge-penalized `RAEB-1 + 10-gene` baseline on binary rapid progression; formal data access proposals to the Kyoto University EGA DAC (`EGAC00001000150`) and EUMDS consortium have been prepared to unlock full 214-patient raw RNA-seq and longitudinal dual-omic clinical annotations in subsequent prospective work. Third, transposable element quantification (`TE_LTR`/`TE_LINE`) was directly available only in Shiozawa BMMNC94 because microarrays (`GSE58831`/`GSE19429`) cannot measure repetitive elements and raw FASTQ/BAM files for `GSE220518` require dedicated repeat-aware realignment; integrating paired DNA methylation clocks (`GSE256394`) and direct repeat-element RNA-seq pipelines represents a high-priority next step.

---

## Tables

### Table 1. Quantitative 41-Variable Official IPSS-M Field Audit Across Eight Public MDS Cohort Resources

| Cohort Resource | Paired N (MDS) | Extra Omics & Compartment | Clinical (3) | Cyto (5) | *TP53* State (3) | Main Genes (15) | Residual (15) | Total (41) | Survival Endpoints | Documented Overlap |
| :--- | :---: | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- | :--- |
| **`IPSSMstudy` Benchmark** | 2,957 | Targeted DNA + CNACS | 3/3 | 5/5 | 3/3 | 15/15 | 15/15 | **41/41** | OS, LFS, AMLt | Reference benchmark |
| **Shiozawa BMMNC94 (Open)** | 94 (73 pure) | BMMNC RNA scores + 67 TE | 3/3 | 4/5 +1p | 2/3 (`17p_UPD`) | 15/15 (`MLL_PTD`) | 12/15 | **36/41** (+1p) | OS, LFS, AMLt (100%) | ≥7/91 (7.7%) w/ `IPSSMstudy` |
| **Shiozawa Full 214 (EGA)** | 214 (152 pure) | CD34⁺ (100) + BMMNC (165) RNA-seq | 3/3 | 1/5 +3p | 1/3 +1p | 14/15 | 12/15 | **31/41** (+4p) | OS, LFS, EFS (100%) | ≥26/206 (12.6%) w/ `IPSSMstudy` |
| **Gerstung 2015 (`GSE58831`)** | 124 seq (91 expr) | CD34⁺ Affymetrix GPL570 | 3/3 | 3/5 +2d | 0/3 +1p | 14/15 (no `MLL_PTD`) | 9/15 | **29/41** (+3d/p) | OS (99.2%), LFS | 116/159 w/ `GSE19429`; ≥9/106 w/ `IPSSMstudy` |
| **TRIAGE-MDS (`GSE220518`/`256394`)** | 169 RNA / 175 EPIC (127 paired) | **BMMNC** *(GEO mislabeled CD34⁺)* RNA-seq + EPIC 850K | 0/3 *(RAEB-1)* | 0/5 | 0/3 | 3/15 *(10 mut in tar.gz)* | 0/15 | **3/41** *(GEO)* | Binary `MDSp` (30/169) | Independent EUMDS LR-MDS |
| **Pellagatti 2018 (`GSE114922`)** | 82 MDS (+8 ctrl) | True CD34⁺ RNA-seq | 0/3 | 0/5 | 0/3 | 3/15 | 0/15 | **3/41** *(GEO)* | None in GEO *(PMC supp)* | Partial Oxford overlap w/ `GSE58831` |
| **Pellagatti 2010 (`GSE19429`)** | 183 (67 non-ov) | CD34⁺ Affymetrix GPL570 | 0/3 | 1/5 +1p | 0/3 | 0/15 | 0/15 | **1/41** (+1p) | OS (183; 61 non-ov) | 116/183 duplicated in `GSE58831` |
| **Cabezón 2021 (`GSE152710`)** | 73 (48 HR-MDS + 25 sAML) | BM 450K Methylation | 0/3 | 0/5 | 0/3 | 0/15 | 0/15 | **0/41** *(GEO)* | Binary AZA response | Independent CETLAM MDS-09 |

*Abbreviations: p = partial; d = derivable from ISCN karyotype string; non-ov = strictly non-overlapping.*

---

### Table 2. Random-Effects Meta-Analysis (Official IPSS-M Adjusted, Strictly Non-Overlapping Cohorts) and Multi-Cohort Stouffer Synthesis

| Prespecified Axis | Endpoint & Adjustment | Cohorts Combined | Total N (Events) | Pooled HR / Stouffer Z | 95% CI | *p*-value | Heterogeneity ($I^2$, $Q_p$) |
| :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| **Pillar 1A: Differentiation Maturity** (`Mature_Myeloid` / `EMK`) | LFS (Official IPSS-M adj HR) | Shiozawa BMMNC + Gerstung CD34⁺ | 154 (45) | **HR = 0.669** | 0.504–0.887 | **0.0053** | 0.0% (0.705) |
| **Pillar 1A: Differentiation Maturity** (`Mature_Myeloid` / `EMK`) | OS (Official IPSS-M adj HR) | Shiozawa BMMNC + Gerstung CD34⁺ | 165 (47) | **HR = 0.737** | 0.551–0.986 | **0.0397** | 0.0% (0.936) |
| **Pillar 1B: Immature Shift** (`Stem−Myeloid` / `IMP−EMK`) | LFS (Official IPSS-M adj HR) | Shiozawa BMMNC + Gerstung CD34⁺ | 154 (45) | **HR = 1.585** | 1.119–2.247 | **0.0096** | 0.0% (0.819) |
| **Pillar 1B: Immature Shift** (`Stem−Myeloid` / `IMP−EMK`) | OS (Official IPSS-M adj HR) | Shiozawa BMMNC + Gerstung CD34⁺ | 165 (47) | HR = 1.373 | 0.983–1.919 | 0.0631 | 0.0% (0.945) |
| **Pillar 1B: Immature Stem/IMP** *(3-Cohort Synthesis)* | LFS + LFS + MDSp (adj 10Mut) | Shiozawa + Gerstung + `GSE220518` | 323 (75) | **Z = +3.001** | — | **0.0027** | Consistent (+) |
| **4th Cohort Replication: `EMK`** *(Non-ov `GSE19429`)* | OS (Uni / RAEB-adjusted HR) | `GSE19429 \ GSE58831` CD34⁺ | 61 (24) | **HR = 0.414 / 0.490** | 0.265–0.647 | **0.0001 / 0.0069** | Standalone C = 0.726 |
| **Pillar 2: BMMNC Effector T-cell (`TIS`)** | OS + MDSp (adj RAEB-1) | Shiozawa BMMNC + `GSE220518` | 252 (50) | **Z = −2.021** | — | **0.0433** | Consistent (−) |
| **Pillar 2: BMMNC Effector T-cell (`TIS`)** | LFS + MDSp (adj 10Mut) | Shiozawa BMMNC + `GSE220518` | 247 (46) | Z = −1.628 | — | 0.1035 | Consistent (−) |
| **Negative Control: Aging/Inflammaging PC1** | LFS / OS (Official IPSS-M adj HR) | Shiozawa BMMNC + Gerstung CD34⁺ | 154 / 165 | HR = 0.821 / 1.019 | 0.702–1.479 *(OS)* | 0.342 / 0.920 | 0.0% (0.666) |
| **Negative Control: AML Fixed `LSC17`** | LFS + MDSp (adj 10Mut) | Gerstung + `GSE220518` | 245 (59) | Z = +0.612 | — | 0.5402 | Null (`GSE19429` C=0.511) |

---

### Table 3. Strictly Out-of-Fold Discrimination, Reclassification, Brier Error, and Decision Curve Summary (Single Prespecified Axis vs Multi-Feature Nested Ridge Cox)

| Cohort & Endpoint (Non-Overlapping) | Model Comparison | N (Ev) | OOF Base C / AUC | OOF New C / AUC | OOF Δ (95% Boot CI) | 2y / Bin cNRI | ΔBrier (3y / Bin) | Mean ΔNB (10–35%) |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Shiozawa BMMNC (OS) | IPSS-M + `TE_LTR_log2` | 83 (20) | 0.8432 | **0.8774** | **+0.0341** (−0.014, +0.111) | +0.312 | **−0.0097** | −0.0148 |
| Shiozawa BMMNC (LFS) | IPSS-M + `DOM_Mature_Myeloid` | 78 (16) | 0.8232 | **0.8333** | **+0.0101** (−0.033, +0.077) | **+0.939** | **−0.0091** | **+0.0214** *(100% thr)* |
| Shiozawa Pure MDS (LFS) | IPSS-M + `DOM_Stem_Progenitor` | 64 (13) | 0.7134 | **0.7373** | **+0.0239** (−0.047, +0.102) | **+1.243** | — | — |
| Shiozawa Pure MDS (LFS) | IPSS-M + 16-Domain Ridge *(Nested CV)* | 64 (13) | 0.7284 | 0.7134 | **−0.0149** (−0.058, +0.018) | −0.071 | — | — |
| Gerstung Pure MDS CD34⁺ (LFS) | IPSS-M + `SIG_EMK_Erythroid_Mega` | 76 (29) | 0.6946 | **0.7176** | **+0.0230** (−0.061, +0.106) | **+0.671** | +0.0141 | −0.0109 |
| Gerstung Pure MDS CD34⁺ (LFS) | IPSS-M + 13-Sig Ridge *(Nested CV)* | 76 (29) | 0.6935 | 0.6904 | **−0.0031** (−0.021, +0.013) | −0.129 | — | — |
| Gerstung Pure MDS CD34⁺ (OS) | IPSS-M + 13-Sig Ridge *(Nested CV)* | 77 (25) | 0.6804 | 0.6675 | **−0.0129** (−0.041, +0.007) | −0.129 | — | — |
| TRIAGE-MDS `GSE220518` (MDSp) | Fair Base (`RAEB1+10Mut`) + `IMP_Stem` | 169 (30) | 0.6367 | **0.6763** | **+0.0396** (−0.027, +0.104) | **+0.475** | **−0.0051** | **+0.0028** *(70% thr)* |
| TRIAGE-MDS `GSE220518` (MDSp) | Fair Base + `Tcell_Effector_TIS` | 169 (30) | 0.6367 | **0.6494** | **+0.0127** (−0.060, +0.089) | +0.155 | — | — |
| TRIAGE-MDS `GSE220518` (MDSp) | Fair Base + `LSC17_fixed` *(Neg Ctrl)* | 169 (30) | 0.6367 | 0.6362 | **−0.0005** (−0.030, +0.032) | +0.409 | — | — |

---

### Table 4. Methodological Positioning Relative to Major MDS Prognostic and Multi-Omic Frameworks

| Study | Primary Modality | Official IPSS-M Baseline | Cross-Cohort Overlap Audit | Compartment Verification | Negative Controls & Ridge Ablation | Open Reproducible Code / DOI |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: |
| Bernard et al. (*NEJM Evid* 2022) [2] | Targeted DNA + Cyto + Clinical | Derivation standard | N/A | N/A | No | Yes (`papaemmelab/ipssm`) |
| Gerstung et al. (*Nat Commun* 2015) [5] | CD34⁺ Microarray + 43-gene DNA | Pre-IPSS-M | No | CD34⁺ only | No | Yes (`gerstung-lab`) |
| Shiozawa et al. (*Blood* 2017) [6] | CD34⁺ & BMMNC RNA-seq + DNA | Pre-IPSS-M | No | Yes | No | Controlled EGA |
| Gerlevik et al. (*eLife* 2024) [7] | BMMNC + CD34⁺ MOFA + TE | IPSS / IPSS-R | No | Separate MOFA | No | Yes (`Karimi-Lab/MDS_MOFA`) |
| Rombaut et al. (*HemaSphere* 2025) [8] | LR-MDS EPIC Methylation + RNA-seq | Cohort-internal | No | GEO GSM mislabeled | No | Partial (EUMDS controlled) |
| **Present Study (Guo et al., 2026)** | **Multi-Cohort Audit + Meta-Benchmark** | **Exact 41-var + best/mean/worst** | **Yes (Fingerprint + Explicit)** | **Yes (57,773-gene proof)** | **Yes (`LSC17`, Aging, Nested Ridge, DCA)** | **Yes (GitHub `v1.0.0` + Zenodo DOI)** |

---

## Figure Legends

- **Figure 1. Official 41-Variable IPSS-M Completeness Audit, Missing-Gene Uncertainty, and Hidden Cross-Cohort Overlap.** (A) Variable-by-variable availability heatmap across eight public MDS datasets evaluated against the official `papaemmelab/ipssm` schema. (B) Out-of-fold ΔC-index sensitivity across `BEST`, `MEAN`, and `WORST` official missing-gene imputation scenarios contrasting incomplete Gerstung (29/41 fields; median width 1.82) versus high-completeness Shiozawa BMMNC (36/41 fields; median width 0.67). (C) Verified explicit and anonymized clinical-mutational fingerprint overlap rates across public cohorts.
- **Figure 2. Computational Proof of GEO Compartment Misannotation in `GSE220518` and Biological Genotype Coupling.** (A) Sample-level separation of `GSE220518` (n = 192; GEO-mislabeled `CD34+`, true BMMNC) versus `GSE114922` (n = 90; true FACS-sorted CD34⁺) using mean within-sample rank percentiles of 7 HSPC versus 9 mature T/NK and myeloid markers across 57,773 shared Ensembl genes. (B) Gene-level median rank percentile shift (`GSE220518` minus `GSE114922`). (C) Biological sanity coupling of prespecified differentiation and T-cell axes across *SF3B1* genotypes and rapid progression (`MDSp`) in `GSE114922` and `GSE220518`.
- **Figure 3. Cross-Cohort Random-Effects Meta-Analysis, 4th-Cohort Independent Replication, and Multi-Cohort Stouffer Synthesis.** (A) DerSimonian-Laird random-effects meta-analysis of strictly non-overlapping, official IPSS-M-adjusted hazard ratios across Shiozawa BMMNC and Gerstung CD34⁺ (`I² = 0%` across all analyses), contrasting Differentiation Maturity and Immature Shift against the null Aging PC1 control. (B) Independent 4th-cohort OS replication in `GSE19429` patients strictly excluded from `GSE58831` (n = 61, 24 deaths), confirming `EMK` protection (`HR = 0.414`, `p = 1.09 × 10⁻⁴`) and AML `LSC17` failure (`HR = 1.093`, `p = 0.684`). (C) Event-weighted directional Stouffer Z-synthesis combining Shiozawa, Gerstung, and `TRIAGE-MDS GSE220518` (N = 245–323).
- **Figure 4. Strictly Out-of-Fold Incremental Discrimination (Single Prespecified Axis vs Nested Ridge Cox) and Decision Curve Analysis.** (A) Paired bootstrap 95% CIs for OOF ΔC-index / ΔAUC demonstrating consistent positive point estimates for single prespecified axes versus performance degradation by multi-feature nested Ridge Cox and AML `LSC17`. (B) Out-of-fold Vickers & Elkin Decision Curve Analysis across clinically actionable 5%–45% risk thresholds (3-year landmark for survival cohorts; binary rapid progression for `GSE220518`).
- **Figure 5. Clinical Spotlight: Re-Stratifying Occult High-Risk Patients Inside Lower-Risk MDS.** (A) Kaplan-Meier LFS in non-overlapping Shiozawa lower-risk IPSS-M patients (n = 56) stratified by `TE_LTR_log2` top tertile (continuous IPSS-M-adjusted `HR = 2.77`, `p = 0.023`). (B) Kaplan-Meier OS in non-overlapping Gerstung lower-risk IPSS-M patients (n = 46) stratified by `SIG_EMK_Erythroid_Mega` median (`Log-rank p = 0.0186`). (C) Two-axis (`IMP` × `T-cell TIS`) rapid progression risk gradient in `TRIAGE-MDS` lower-risk MDS (`n = 169`: 8.2% vs 18.3% vs 26.5%; `p_trend = 0.0173`, High vs Low OR = `4.01`, `p = 0.0307`).

---

## Declarations

- **Author Contributions (CRediT):** **Chao Guo:** Conceptualization, Methodology, Software, Formal Analysis, Investigation, Visualization, Writing – Original Draft, Supervision. **Ya-yue Gao:** Investigation, Validation, Clinical Interpretation, Writing – Review & Editing. **Zhen-ling Li:** Conceptualization, Clinical Supervision, Resources, Writing – Review & Editing. All authors read and approved the final manuscript.
- **Funding:** Not applicable.
- **Statement on Conflict of Interest:** No conflict of interest was reported.
- **Ethics Approval:** This study performed secondary analyses exclusively on publicly available, de-identified genomic and clinical datasets; institutional ethics approval and patient informed consent were obtained by the original contributing studies.
- **Data and Code Availability:** All reproducible Python and R analysis scripts (`scripts/01`–`17`), 41-variable IPSS-M audit tables, derived modeling matrices, and figure-generation code are openly available on GitHub at https://github.com/shuragc/beyond-ipssm-mds-multiomics (release `v1.0.0`, MIT License) and permanently archived on Zenodo at https://doi.org/10.5281/zenodo.25173254 (Concept DOI: https://doi.org/10.5281/zenodo.25173253). Public datasets analyzed were obtained from `papaemmelab/IPSSMstudy`, NCBI GEO (`GSE58831`, `GSE19429`, `GSE114922`, `GSE220518`, `GSE256394`, `GSE256396`, `GSE152710`), `gerstung-lab/MDS-expression`, and `Karimi-Lab/MDS_MOFA`.

---

## References

1. Khoury JD, Solary E, Abla O, et al. The 5th edition of the World Health Organization Classification of Haematolymphoid Tumours: Myeloid and Histiocytic/Dendritic Neoplasms. *Leukemia*. 2022;36(7):1703–1719.
2. Bernard E, Tuechler H, Greenberg PL, et al. Molecular International Prognostic Scoring System for Myelodysplastic Syndromes. *NEJM Evidence*. 2022;1(7):EVIDoa2200008.
3. Sauta E, Robin M, Bersanelli M, et al. Real-World Validation of Molecular International Prognostic Scoring System for Myelodysplastic Syndromes. *Journal of Clinical Oncology*. 2023;41(15):2827–2842.
4. Bersanelli M, Travaglino E, Meggendorfer M, et al. Classification and Personalized Prognostic Assessment on the Basis of Clinical and Genomic Features in Myelodysplastic Syndromes. *Journal of Clinical Oncology*. 2021;39(11):1223–1233.
5. Gerstung M, Pellagatti A, Malcovati L, et al. Combining gene mutation with gene expression data improves outcome prediction in myelodysplastic syndromes. *Nature Communications*. 2015;6:5901.
6. Shiozawa Y, Malcovati L, Gallì A, et al. Gene expression and risk of leukemic transformation in myelodysplasia. *Blood*. 2017;130(24):2642–2653.
7. Gerlevik S, Karimi MM, et al. Identification of novel myelodysplastic syndromes prognostic subgroups by integration of inflammation, cell-type composition, and immune signatures in the bone marrow. *eLife*. 2024;13:RP97096.
8. Rombaut D, Sandmann S, Tekath T, et al. Somatic mutations and DNA methylation identify a subgroup of poor prognosis within lower-risk myelodysplastic syndromes. *HemaSphere*. 2025;9(1):e70073.
9. Sompairac N, Zhang X, Kordasti S, et al. Immune-based risk score derived from bulk and single-cell transcriptomics enhances prognostic stratification in myelodysplastic syndromes. *Blood* / EHA Annual Congress Abstracts. 2024–2025.
10. Pellagatti A, Armstrong RN, Steeples V, et al. Impact of spliceosome mutations on RNA splicing in myelodysplasia: dysregulated genes/pathways and clinical associations. *Blood*. 2018;132(12):1225–1240.
11. Pellagatti A, Cazzola M, Giagounidis A, et al. Deregulated gene expression pathways in myelodysplastic syndrome hematopoietic stem cells. *Leukemia*. 2010;24(4):756–764.
12. Cabezón M, Malinverni R, Bargay J, et al. Different methylation signatures at diagnosis in patients with high-risk myelodysplastic syndromes and secondary acute myeloid leukemia predict azacitidine response and longer survival. *Clinical Epigenetics*. 2021;13:9.
13. Ng SWK, Mitchell A, Kennedy JA, et al. A 17-gene stemness score for rapid determination of risk in acute leukaemia. *Nature*. 2016;540(7633):433–437.
14. Vickers AJ, Elkin EB. Decision curve analysis: a novel method for evaluating prediction models. *Medical Decision Making*. 2006;26(6):565–574.
15. Collins GS, Moons KGM, Dhiman P, et al. TRIPOD+AI statement: updated guidance for reporting clinical prediction models that use regression or machine learning methods. *BMJ*. 2024;385:e078378.
