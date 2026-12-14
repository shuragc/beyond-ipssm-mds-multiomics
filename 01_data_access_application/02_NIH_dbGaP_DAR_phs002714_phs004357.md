# NIH dbGaP 数据申请包：`phs002714` + `phs004357`（The National MDS Study + Digital Histopathological Slide Images）

> **适用数据集**：
> - **`phs002714`**：*The National Myelodysplastic Syndromes (MDS) Study*（临床、纵向随访、细胞遗传学、靶向 NGS / TOPMed WGS）
> - **`phs004357`**：*The National Myelodysplastic Syndromes (MDS) Study - Digital Histopathological Slide Images*（数字骨髓病理切片 WSI，约 1,685 例受试者）
> - **配套平台**：NIH dbGaP Authorized Access + NHLBI BioData Catalyst（及可选 NHLBI BioLINCC）

---

## 一、提交前资格与合规自查（必须全部满足）

- [ ] **⚠️ 司法管辖与合规红线（`NOT-OD-25-083` / `28 CFR Part 202`）**：确认申请 PI、所有拟参与分析的内部下载人员（Internal Downloaders）及依托机构**均不在** NIH 2025 年 4 月 4 日起生效的受限名单内（即不位于中国[含港澳]、俄罗斯、伊朗、朝鲜、古巴、委内瑞拉）。*若机构位于受限地区，请勿提交本申请，转用本目录下 `03_EGA_DAA_EGAD00001003891.md` 的 EGA 方案。*
- [ ] **PI 资格与 eRA Commons 账号**：申请人须为机构常任/独立 PI（equivalent to tenure-track faculty / senior scientist），拥有有效的 **eRA Commons ID**。
- [ ] **Signing Official (SO) 确认**：明确本机构负责签署 NIH Data Use Certification (DUC) 的授权签字官（SO）及 IT 安全官（IT Director）。
- [ ] **现场核对实时 Consent Groups（DULs）**：登录 dbGaP 官方页面核对 `phs002714`（[study page](https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs002714)）与 `phs004357`（[study page](https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs004357)）当前最新版本（如 `v*.p*`）下开放的全部 Consent Groups（例如 `HMB`、`DS-MDS`、`GRU`、`IRB`、`NPU` 等）：
  - 若某 Consent Group 带有 **`IRB`** 修饰符，须提前取得本机构 IRB 批准函或正式的不涉及人类受试者研究（NHSR）书面认定函并随 DAR 上传。
  - 若带有 **`NPU`**（Not-for-Profit Use Only），确保项目完全为非营利学术研究（并在 RUS 中显式声明）。
- [ ] **云计算声明（强烈建议勾选）**：因 `phs004357`（数字病理全切片图像，体量极大）与 WGS 文件庞大，建议在 DAR 中勾选 **Cloud Computing Use**，并指定在 **NHLBI BioData Catalyst**（Seven Bridges / Terra）受控云环境内直接分析，无需本地下载原始大规模影像和测序数据，这也有助于加速 DAC 审批。

---

## 二、Research Use Statement（RUS，英文提交终稿模板）

> **NIH 官方字数上限**：严格 **≤ 2,200 字符（含空格）**（当前模板实测 **1,956 字符**，预留 244 字符余量）。  
> **使用说明**：下方英文正文已按 NIH DAC 审查五大要件撰写并预留字符余量；提交前请替换 `[方括号]` 内容，并用字数统计工具复核总字符数（含空格）不超过 2,200。

```text
Objectives: Although the Molecular International Prognostic Scoring System (IPSS-M) integrates clinical variables, cytogenetics, and 31 mutated genes in myelodysplastic syndromes (MDS), substantial outcome heterogeneity remains, especially in lower-risk MDS and precursor states. We aim to develop and validate an incremental multimodal prognostic model combining clinical, cytogenetic, genomic, and bone marrow digital histopathology features to improve prediction of leukemia-free survival (LFS), overall survival (OS), and AML transformation beyond IPSS-M.

Study Design and Analysis Plan: We will conduct secondary longitudinal survival analyses linking baseline/follow-up clinical and genomic data from phs002714 with digital histopathological slide images from phs004357. Evaluated phenotypes include demographics, blood counts (Hb, platelets, ANC), bone marrow blasts, WHO/ICC subtype (MDS, MDS/MPN, CCUS/ICUS), karyotype/FISH, patient-reported outcomes, therapies (HMAs, stem cell transplant), and OS/LFS/AML transformation. Targeted panels and WGS will be used to compute standardized IPSS-R/IPSS-M scores (including TP53 multi-hit status) and extract additional somatic, structural, and copy-number alterations. Digital slides will be analyzed using weakly supervised multiple-instance learning to derive morphological embeddings. Penalized Cox and competing-risks models with nested cross-validation will quantify incremental performance (delta C-index, calibration, net reclassification) over IPSS-M.

Data Use Consistency and Collaborations: This non-commercial academic study focuses exclusively on MDS and myeloid neoplasms, matching study Data Use Limitations (HMB/disease-specific MDS research). No participant re-identification will be attempted; only aggregate findings and code will be shared. Analyses will run within NHLBI BioData Catalyst. [Collaborations: None external to the PI's institution / OR list collaborator & institution.]
```

---

## 三、Non-Technical Summary（NTS，英文提交终稿模板）

> **NIH 官方字数上限**：严格 **≤ 1,100 字符（含空格）**（当前模板实测 **949 字符**，预留 151 字符余量）。  
> **注意**：DAR 获批后，本段内容将在 dbGaP 官网**公开展示**，面向非专业公众，须避免生僻专业缩写和复杂统计术语。

```text
Myelodysplastic syndromes (MDS) are a group of bone marrow disorders in which the body cannot produce enough healthy blood cells, and some patients progress to acute myeloid leukemia. Doctors currently estimate a patient's outlook using standard clinical scores that combine blood counts, chromosome changes, and mutations in specific genes. However, patients with the same risk score can still experience very different outcomes. In this study, we will analyze de-identified clinical records, genetic data, and digital bone marrow microscopy images from the National MDS Study. Using modern statistical and artificial intelligence methods, we will test whether combining microscopic bone marrow features and broader genetic information with existing clinical risk scores can more accurately predict survival and leukemia progression. Improving risk prediction may help doctors better tailor monitoring and treatment decisions for patients with MDS.
```

---

## 四、中文对照与填写微调指南（供内部审核/伦理提交参考）

### 1. RUS 核心逻辑中文对照
- **研究目标（Objectives）**：在现有标准 IPSS-M（临床 + 核型 + 31 基因）基础上，结合 `phs002714` 的纵向临床/核型/基因组（含 WGS）与 `phs004357` 的骨髓数字病理切片（WSI），构建增量式多模态预后分层模型，提升对无白血病生存期（LFS）、总生存期（OS）及 AML 转化的预测效能（尤其是低危与前驱状态人群）。
- **研究设计与分析计划（Study Design & Analysis Plan）**：明确列出全部申请拟使用的表型变量（血常规、原始细胞、分型、核型/FISH、PROs、HMA/移植治疗史与生存结局）、遗传变量（靶向 panel 与 WGS 结构/拷贝数变异、TP53 多重打击）以及影像模态（弱监督多实例学习 MIL 提取形态学嵌入）；采用固定 IPSS-M 基线的惩罚 Cox 与竞争风险模型，通过嵌套交叉验证评估 ΔC-index、校准度与净重分类改善（NRI）。
- **DUL 一致性与合作声明**：明确本项研究为纯学术非营利（若含 NPU 限制）、严格限定于 MDS 与相关髓系肿瘤、绝不尝试个体再识别、仅公开发表汇总结果与开源代码，并在 **NHLBI BioData Catalyst** 授权云平台开展分析。

### 2. 提交时的 4 个高频避坑细节
1. **精确替换括号内的 DUL 措辞**：若线上勾选的 Consent Group 为 `DS-MDS-IRB-NPU`，可将 RUS 倒数第三句中的 `(HMB/disease-specific MDS research)` 直接改为页面显示的确切 Consent Group 名称，确保与 DAC 审核表逐字匹配。
2. **明确说明跨数据集关联目的**：在同一个 DAR 项目下同时勾选 **`phs002714`** 和 **`phs004357`**，并在 RUS 中显式写出两者通过去标识化受试者 ID 联动（本模板已写明），避免因分拆申请导致审批不同步。
3. **Cloud Computing 勾选说明**：在 dbGaP DAR 表单的 Cloud Use 部分，填写计划使用的云平台（**NHLBI BioData Catalyst powered by Seven Bridges** 或 **Terra**）以及本机构 IT 安全负责人的联系方式。
4. **若需同步申请 BioLINCC 临床表**：如发现 dbGaP 某版本中临床随访字段（如详细 PROs 或后续治疗日期）需由 NHLBI BioLINCC 补充，可凭同一份研究计划向 [NHLBI BioLINCC](https://biolincc.nhlbi.nih.gov/) 提交关联临床数据请求。
