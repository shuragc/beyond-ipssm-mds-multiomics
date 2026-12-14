# EUMDS / MDS-RIGHT（TRIAGE-MDS）去标识化临床与 IPSS-M 数据申请函

> **依据来源**：Rombaut et al., *HemaSphere* 2025; 9:e70073（`PMC11754767`，PMID `39850648`）原文 Data Availability Statement：  
> *"Proposals for access to EUMDS de-identified data can be addressed to L.M."*（**Prof. Luca Malcovati**, University of Pavia & Fondazione IRCCS Policlinico San Matteo, Pavia, Italy；亦可抄送通讯作者 **Prof. Michaela Fontenay**, Institut Cochin, Université Paris Cité）  
> **已公开并已在本地拉取的配对组学数据**：  
> - `GSE220518`：185 例 LR-MDS BMMNC RNA-seq 原始计数与 10 基因突变/进展标签（`UPN1..UPN256`）  
> - `GSE256394`：175 例 LR-MDS Infinium MethylationEPIC 850K 甲基化矩阵（其中 **127 例与 `GSE220518` 通过 `UPN` 精确双组学配对**）

---

## 一、申请要点说明

- **我们缺什么（精准诉求）**：GEO 已经公开了全部 RNA-seq 计数、EPIC 850K 甲基化 β 值、10 个高频基因突变（`meta_MDS.txt`）与二分类快速进展（`MDS` vs `MDSp`），但**缺少按 `UPN` 索引的去标识化临床与完整 IPSS-M 字段**——具体为：基线血象（Hb、Plt、ANC、BM blasts%）、细胞遗传学（`CYTO_IPSSR`、`del(5q)`、`del(7/7q)`、`del(17p)`、`complex`）、55 基因面板计算所得官方 `IPSS-M` 连续分值/分级（或 31 个 IPSS-M 核心基因与 `TP53` 等位状态）、甲基化聚类标签（C1–C4），以及随访时间与结局（`OS_YEARS/STATUS`、`LFS_YEARS/STATUS`、`AMLt`）。
- **为什么只申请极简去标识化表（提高通过率的关键技巧）**：明确告知不索要任何可识别信息（日期/中心/姓名缩写），仅请求按 GEO 已公开 `UPN` 编号索引的**标准化去标识化分析表**，甚至可直接邀请对方作为合作者/审阅者参与联合验证！

---

## 二、英文正式申请邮件模板（发给 Prof. Luca Malcovati & Prof. Michaela Fontenay）

> **Subject:** Research Proposal for Access to De-identified EUMDS Clinical & IPSS-M Data Linked to `GSE220518` / `GSE256394` (Rombaut et al., *HemaSphere* 2025)

Dear Professor Malcovati (and Professor Fontenay),

I hope this message finds you well. We read with great admiration your recent landmark study in *HemaSphere* (*"Somatic mutations and DNA methylation identify a subgroup of poor prognosis within lower-risk myelodysplastic syndromes"*, Rombaut et al., 2025; PMID: 39850648), which powerfully demonstrates how integrating somatic genomics, DNA methylation, and bone marrow transcriptomics uncovers high-risk biology within lower-risk MDS.

Following the Data Availability Statement of your paper (*"Proposals for access to EUMDS de-identified data can be addressed to L.M."*), we are writing on behalf of Chao Guo, Ya-yue Gao, and Zhen-ling Li at the Department of Hematology, China-Japan Friendship Hospital, Beijing, China, to submit a concise academic proposal requesting access to the **de-identified clinical, IPSS-M, and survival outcome table** linked by `UPN` identifier to the publicly deposited GEO cohorts **`GSE220518`** (RNA-seq, n=185 LR-MDS) and **`GSE256394`** (EPIC 850K methylation, n=175 LR-MDS; n=127 paired multi-omic cases).

### Brief Research Proposal
- **Objective:** To evaluate whether low-dimensional, biologically prespecified multi-omic axes—specifically (1) hematopoietic erythroid/megakaryocytic vs. immature progenitor differentiation programs (EMK/IMP), (2) bone marrow immune microenvironment signatures, and (3) DNA methylation / epigenetic derepression profiles—provide reproducible incremental prognostic discrimination (out-of-fold ΔC-index, time-dependent AUC, and IPCW continuous NRI/IDI) **beyond the official IPSS-M score** for predicting leukemia-free survival (LFS) and overall survival (OS) in lower-risk MDS.
- **Preliminary Progress:** We have already downloaded and processed the public `GSE220518` count matrix (`meta_MDS.txt`) alongside independent MDS cohorts (`IPSSMstudy`, Shiozawa et al. *Blood* 2017, and Gerstung et al. *Nat Commun* 2015) using the official `papaemmelab/ipssm` R framework. In our pilot cross-validated analyses, prespecified differentiation and epigenetic/transposable-element axes showed consistent independent signals specifically within lower-risk IPSS-M patients.
- **Minimal De-identified Variables Requested (indexed strictly by GEO `UPN`):**
  1. Baseline demographics & hematology: Age (at diagnosis), Sex, Hemoglobin (g/dL), Platelets (G/L), ANC, Bone Marrow Blasts (%), WHO subtype;
  2. Cytogenetics & Molecular / IPSS-M: `CYTO_IPSSR`, `del(5q)`, `del(7/7q)`, `del(17p)`, `complex`, official `IPSS-M` continuous score and risk category (and, if permissible, binary status of the 31 IPSS-M genes / *TP53* allelic state from the 55-gene panel);
  3. Methylation Cluster assignment (C1–C4 from Rombaut et al., 2025);
  4. De-identified follow-up endpoints (in years or days, without calendar dates): OS time/status, LFS time/status, and AML transformation time/status.

### Governance, Privacy, and Collaboration
- All analyses will be conducted strictly for non-commercial academic research under China-Japan Friendship Hospital's data security and ethics policies (`[IRB / Ethics reference if applicable]`). Funding: Not applicable. Conflict of interest: No conflict of interest was reported.
- No direct patient identifiers or calendar dates are requested, and the de-identified data will never be redistributed to third parties.
- We would be delighted to follow the official EUMDS / MDS-RIGHT data access review procedure (including signing any required Data Transfer Agreement) and would warmly welcome any guidance or collaborative input from the EUMDS consortium.

Please let us know the appropriate EUMDS proposal form or Data Access Committee procedure to initiate formal review. Thank you very much for your time, leadership in MDS research, and consideration.

With kind regards,

Chao Guo, MD/PhD (on behalf of Ya-yue Gao and Zhen-ling Li)  
Department of Hematology  
China-Japan Friendship Hospital, Beijing, China  
Email: guochao@cjfh.org.cn | ORCID: https://orcid.org/0000-0003-3729-4594
