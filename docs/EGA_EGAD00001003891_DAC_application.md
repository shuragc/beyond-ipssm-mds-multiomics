# EGA Data Access Request (DAR) — Research Proposal & Application Package

> **目标数据集**：`EGAD00001003891` (*Transcriptome sequencing of myelodysplasia*)  
> **所属研究**：`EGAS00001002346`（Shiozawa et al., *Blood* 2017; 130(24): 2642–2653）  
> **数据访问委员会（DAC）**：`EGAC00001000150` — Department of Pathology and Tumor Biology, Kyoto University Data Access Committee（Prof. Seishi Ogawa 课题组）  
> **EGA 申请入口**：https://ega-archive.org/datasets/EGAD00001003891 （通过 EGA Portal 提交或邮件联系 DAC 签署 Data Access Agreement [DAA]）

---

## 一、提交前准备清单（Checklist）

1. **机构邮箱与 PI 资质**：EGA 账号必须使用**高校/医院/研究所官方机构邮箱**（不接受 Gmail/QQ/163 等个人邮箱），需由 Principal Investigator（PI）或经 PI 授权的团队成员提交，并由单位科研管理/法务部门（Institutional Signing Official）在 DAA 上签字盖章。
2. **伦理合规说明**：本研究属于对已去标识化人类转录组数据的二次生物信息学分析（Secondary Analysis of De-identified Data）；请提前确认所在机构 IRB/伦理委员会是否需要备案或出具 Exemption 证明。
3. **计算安全环境**：说明原始 FASTQ/BAM 或计数文件将存储在具备访问权限控制、加密存储且禁止未经授权下载/再分发的机构内部服务器或受控工作站中，绝不尝试对患者进行重新识别（No Re-identification）。
4. **填表替换字段**：下文英文申请书模板中以 `[...]` 标出的占位符，请在提交前替换为您的真实姓名、单位、职位、机构邮箱与 IRB 编号。

---

## 二、英文正式申请书模板（直接粘贴至 EGA DAR / 邮件附件）

### 1. Application Metadata

- **Dataset Requested:** `EGAD00001003891` (Study: `EGAS00001002346`)
- **Data Access Committee:** `EGAC00001000150` (Department of Pathology and Tumor Biology, Kyoto University)
- **Principal Investigator:** Chao Guo, MD/PhD (ORCID: `0000-0003-3729-4594`)
- **Institution & Department:** Department of Hematology, China-Japan Friendship Hospital, Beijing, China
- **Institutional Email:** `guochao@cjfh.org.cn`
- **Authorized Data Users:** Chao Guo (`guochao@cjfh.org.cn`), Ya-yue Gao, Zhen-ling Li (Department of Hematology, China-Japan Friendship Hospital)
- **Project Title:** *Beyond IPSS-M: Integrating Transcriptomic Differentiation Programs, Bone Marrow Immune Microenvironment, and Transposable Element Derepression to Refine Risk Stratification in Myelodysplastic Neoplasms (MDS)*

---

### 2. Scientific Lay Summary (≤ 250 words, for EGA Portal form)

Myelodysplastic neoplasms (MDS) are clinically and biologically heterogeneous clonal myeloid disorders. While the Molecular International Prognostic Scoring System (IPSS-M) integrates blood counts, bone marrow blasts, cytogenetics, and somatic mutations across 31 recurrent genes, substantial outcome heterogeneity persists—particularly among lower-risk IPSS-M patients who experience rapid progression or early mortality. Building on the landmark RNA-sequencing cohort established by Shiozawa et al. (*Blood* 2017; `EGAD00001003891`), this study aims to evaluate whether low-dimensional, biologically grounded transcriptomic axes—specifically hematopoietic differentiation/maturity programs (erythroid/megakaryocytic [EMK] versus immature progenitor [IMP] states), immune microenvironment deconvolution, and transposable element (LTR/LINE) derepression—provide reproducible incremental prognostic value beyond the official IPSS-M score for leukemia-free survival (LFS) and overall survival (OS). Access to raw/aligned RNA-sequencing data from both the CD34⁺ (n=100) and bone marrow mononuclear cell (BMMNC, n=165) fractions in `EGAD00001003891` will enable uniform quantification of gene expression, alternative splicing, and transposable element abundance across the full 214-patient cohort, rigorous cell-compartment comparison (CD34⁺ vs. BMMNC), and strict cross-validated incremental modeling alongside independent public cohorts (`GSE58831`, `GSE114922`, `GSE220518`/`GSE256394`). All analyses will strictly respect patient privacy, adhere to the Kyoto University DAC Data Access Agreement, and explicitly account for any cohort overlap with the IWG-PM IPSS-M development dataset.

---

### 3. Detailed Research Proposal & Justification for `EGAD00001003891`

#### Background and Rationale
The Molecular International Prognostic Scoring System (IPSS-M; Bernard et al., *NEJM Evidence* 2022) has established a new benchmark for MDS prognostication. However, targeted DNA sequencing captures static clonal genetics and does not directly measure functional hematopoietic differentiation block, bone marrow immune dysregulation, aberrant RNA splicing burden, or global epigenetic derepression (such as endogenous retrovirus/transposable element reactivation).

In preliminary pilot analyses conducted by our group using publicly available derived gene-set scores from the Pavia BMMNC subset (`n=94`; excluding patients overlapping with the IWG-PM 2,957-patient IPSS-M development cohort) and independent CD34⁺ microarray data (`GSE58831`/`GSE19429`, non-overlapping `n=76–82`), we reproduced official IPSS-M scores (`r = 0.9998` against `IPSSMstudy`) and observed two promising, IPSS-M-independent biological axes:
1. **Hematopoietic Differentiation Axis (EMK/Mature Myeloid vs. Immature Progenitor):** Independently associated with LFS beyond official IPSS-M across both BMMNC (`adj-HR = 0.62`, LRT `p = 0.048`) and CD34⁺ cohorts (`adj-HR = 0.70`, LRT `p = 0.049`, out-of-fold ΔC-index `+0.023`).
2. **Transposable Element (TE) Derepression (LTR/LINE):** Independently associated with OS (`adj-HR = 1.78`, LRT `p = 0.022`, out-of-fold ΔC-index `+0.034`) and strongly stratified occult high-risk events within lower-risk IPSS-M patients (`adj-HR = 2.77`, `p = 0.023`).

#### Why Full Controlled Access to `EGAD00001003891` is Essential
Publicly released secondary repositories contain only pre-aggregated pathway scores for a subset of 94 BMMNC samples. To conduct a statistically powered, methodologically unbiased validation across the full Shiozawa et al. cohort (`n=214`; `n=100` CD34⁺ and `n=165` BMMNC), controlled access to `EGAD00001003891` is required to:
1. **Quantify full-transcriptome gene expression and transposable element (LTR/LINE/ERV) abundance uniformly** using a single standardized pipeline (STAR + featureCounts/Salmon + TEtranscripts) across all 214 patients, eliminating platform/preprocessing heterogeneity.
2. **Directly compare paired CD34⁺ vs. BMMNC compartments** within the same patients to disentangle cell-intrinsic progenitor programs (EMK/IMP, splicing isoforms, TE derepression) from bone marrow microenvironment signals (T-cell exhaustion, myeloid/erythroid deconvolution via reference single-cell atlases such as BoneMarrowMap).
3. **Perform rigorously cross-validated incremental prognostic modeling** (fixing official IPSS-M weights and testing low-dimensional transcriptomic add-ons via repeated nested CV, time-dependent AUC, and IPCW continuous NRI/IDI), with explicit sensitivity analyses excluding any patients overlapping with the IWG-PM IPSS-M development cohort.

#### Data Security, Governance, and Publication Plan
- **Data Protection:** All downloaded files from `EGAD00001003891` will be stored exclusively on Department of Hematology, China-Japan Friendship Hospital's access-controlled, encrypted research server (`[Server/HPC description]`) accessible only to the named authorized analysts listed in this application. No raw individual-level sequence data will be redistributed, uploaded to third-party public servers, or shared with unauthorized personnel.
- **No Re-identification:** We explicitly commit that we will never attempt to re-identify any research participant or link sequencing data to external identifiable records.
- **Dissemination & Attribution:** Only aggregated statistical summaries, model coefficients, and validation performance metrics will be published in peer-reviewed journals. We will fully cite Shiozawa et al. (*Blood* 2017) and acknowledge `EGAS00001002346` / `EGAD00001003891` and the Kyoto University DAC (`EGAC00001000150`) in all resulting publications.
- **Duration:** Requested access period of **24 months** (`[Start Date]` – `[End Date]`), after which raw data will be securely deleted unless renewal is approved.

---

### 4. Cover Email Template (发送至 Kyoto University DAC / Prof. Seishi Ogawa 联系人)

> **Subject:** Data Access Request for EGA Dataset `EGAD00001003891` (`EGAS00001002346`) — Multi-Omic Risk Stratification Beyond IPSS-M in MDS

Dear Members of the Department of Pathology and Tumor Biology Data Access Committee (`EGAC00001000150`),

We are writing to formally request controlled access to EGA dataset **`EGAD00001003891`** (Study `EGAS00001002346`, *"Transcriptome sequencing of myelodysplasia"*, Shiozawa et al., *Blood* 2017) for an academic research project led by Chao Guo at the Department of Hematology, China-Japan Friendship Hospital (co-investigators: Ya-yue Gao, Zhen-ling Li).

Our project investigates whether biologically grounded transcriptomic programs—specifically hematopoietic lineage differentiation (EMK vs. IMP), bone marrow immune deconvolution, and transposable element (LTR/LINE) expression—provide reproducible incremental prognostic value beyond the Molecular International Prognostic Scoring System (IPSS-M) for predicting leukemia-free and overall survival in MDS. Access to the full CD34⁺ and BMMNC RNA-seq dataset in `EGAD00001003891` will allow us to perform standardized gene and transposable-element quantification across all 214 patients and directly compare CD34⁺ versus BMMNC prognostic signals under strict cross-validation.

Please find attached our research proposal and institutional details. We would be grateful if you could provide the Data Access Agreement (DAA) for execution by our Institutional Signing Official and advise on any additional documentation required by the committee.

Thank you very much for your time and consideration.

Sincerely,  
Chao Guo, MD/PhD  
Department of Hematology, China-Japan Friendship Hospital, Beijing, China  
Email: guochao@cjfh.org.cn | ORCID: https://orcid.org/0000-0003-3729-4594
