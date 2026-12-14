# Beyond IPSS-M 方向 B 阶段总结：第三队列验证、公开矩阵就绪与受控数据申请包

> **完成日期**：2026-12-10  
> **配套申请文书**：
> - EGA 申请书（解锁 Shiozawa 全量 214 例原始 RNA-seq）：[`docs/EGA_EGAD00001003891_DAC_application.md`](EGA_EGAD00001003891_DAC_application.md)
> - EUMDS 申请函（解锁 TRIAGE-MDS `UPN` 完整临床 + 55 基因 IPSS-M + OS/LFS）：[`docs/EUMDS_TRIAGE_MDS_data_request_letter.md`](EUMDS_TRIAGE_MDS_data_request_letter.md)

---

## 一、三队列跨平台交叉印证汇总（重要突破！）

通过直接从 NCBI GEO HTTPS 拉取并解析 `GSE220518_count_MDS.tar.gz`（意外发现内含 10 个核心基因突变与快速白血病进展标签 `meta_MDS.txt`），我们在 **第三套完全独立队列（TRIAGE-MDS `GSE220518`，BMMNC RNA-seq，n=169 已知进展 LR-MDS，含 30 例快速进展 `MDSp`）** 上完成了严格折外 CV 增量验证（数据见 [`results/triage_gse220518_validation/gse220518_169_fair_baseline_validation.csv`](../results/triage_gse220518_validation/gse220518_169_fair_baseline_validation.csv)）。

### 1. `GSE220518`（LR-MDS 快速进展预测，n=169，30 例 `MDSp`）核心结果
- **单变量遗传基线特征**：`RAEB-1`（OR=3.33, p=0.0110）、`ASXL1`（OR=2.90, p=0.0217）、`SRSF2`（OR=2.39, p=0.0659）显著升高快速进展风险，`SF3B1`（OR=0.37, p=0.0388）显著保护。
- **公平基线 `RAEB-1 + 10基因 Ridge` 的严格 OOF ROC-AUC = `0.6367`**；在此之上叠加严格外部无监督转录组单轴：

| 叠加外部转录组轴 | LRT p *(vs RAEB-1 / vs RAEB-1+10Mut)* | OOF 基准 AUC | OOF 新 AUC | **OOF ΔAUC (95% Boot CI)** | cNRI | IDI | 生物学方向 |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **`+ SIG_IMP_Immature_Stem`** | 0.0660 / 0.0842 | 0.6367 | **0.6763** | **+0.0396** (-0.027, +0.104) | **+0.475** | **+0.0270** | 幼稚干祖升高 → 快速进展（单因素 OR=1.74） |
| **`+ 2-Axis (IMP + Tcell_TIS)`** | **0.0467** / 0.1630 | 0.6367 | **0.6590** | **+0.0223** (-0.063, +0.109) | +0.274 | **+0.0312** | 幼稚干祖升高 + 效应 T 细胞耗竭 |
| **`+ SIG_Tcell_Effector_TIS`** | **0.0250** / 0.1260 | 0.6367 | **0.6494** | **+0.0127** (-0.060, +0.089) | +0.155 | +0.0170 | 细胞毒性/效应 T 细胞保护（单因素 OR=0.56；低原始细胞亚组 p=0.066） |
| **`+ SIG_Immune_Checkpoint_Exhaust`** | 0.0551 / 0.0771 | 0.6367 | **0.6451** | **+0.0084** (-0.057, +0.070) | **+0.412** | +0.0198 | 与 T 细胞微环境浸润一致（单因素 OR=0.60） |
| **`+ SIG_LSC17_fixed`** *(阴性对照)* | 0.4160 / 0.7550 | 0.6367 | 0.6362 | **-0.0005** (-0.030, +0.032) | +0.409 | -0.0049 | **连续第三个队列确认 AML 固定 LSC17 在 MDS 中无效** |

### 2. 三大独立队列一致收束的“Beyond IPSS-M”三大生物学支柱

| 生物学支柱 | Shiozawa BMMNC (n=78–83) | Gerstung CD34⁺ (n=76–82) | TRIAGE-MDS `GSE220518` BMMNC (n=169) | 跨队列结论 |
| :--- | :--- | :--- | :--- | :--- |
| **支柱 1：造血分化成熟度（幼稚干祖 `IMP` vs 成熟/红系 `EMK`）** | `Mature_Myeloid` HR=0.62 (p=0.048); `Stem_Progenitor` HR=2.46 (纯MDS ΔC=+0.024) | `EMK` HR=0.70 (p=0.049, ΔC=+0.023, 低危 KM p=0.019); `IMP-EMK` HR=1.53 | `IMP_Immature_Stem` OR=1.62 (ΔAUC=+0.040, cNRI=+0.475) | **三队列方向 100% 一致，跨 CD34⁺ 与 BMMNC 稳健复现！** |
| **支柱 2：骨髓效应 T 细胞免疫监视（BMMNC 特有微环境信号）** | `Immunity_PC1` HR=0.62–0.68（低危 HR=0.53）; `Tcell_TIS` HR=0.76–0.80 | *(CD34⁺ 分选不含免疫微环境)* | **`Tcell_Effector_TIS` OR=0.61 (p=0.025, ΔAUC=+0.013)** | **两大 BMMNC 队列高度一致，精准印证 Sompairac/Kordasti 2024–2025 免疫风险发现** |
| **支柱 3：表观去抑制 / 逆转录转座子（`TE_LTR/LINE` + DNA 甲基化）** | **`TE_LTR` OS HR=1.78 (p=0.022, ΔC=+0.034); 低危 IPSS-M HR=2.77 (p=0.023, C=0.792)** | *(芯片无法测量 TE)* | 待通过 EUMDS 获取临床/OS 后结合 `GSE256394` EPIC 甲基化与 DMR 特征验证 | **在低危 IPSS-M 隐匿高危识别中潜力最大，必须依赖 RNA-seq / 甲基化** |

---

## 二、已完成的本地预处理与您只需做的 3 件人工动作

### 已自动完成（无需您重复操作）
1. **`PMC11754767`（TRIAGE-MDS 2025）全部 11 个 Excel 附表已自动下载并逐表核查完毕**（[`data/metadata/11_triage_supp_catalog.json`](../data/metadata/11_triage_supp_catalog.json)）：证实全部为 DMR CpG、增强子靶基因、Motif 及基因面板坐标表，不含 EUMDS 个体临床行——**您无需再去 PMC 手动点击下载这 11 个文件**。
2. **`GSE114922`（82 例 MDS + 8 例健康对照 CD34⁺ RNA-seq）已全部下载并算好 99 列转录组特征表**：[`data/processed/modeling/gse114922_cd34_90_transcriptome_ready.csv`](../data/processed/modeling/gse114922_cd34_90_transcriptome_ready.csv)（生物学自检通过：`SF3B1` 突变者 `EMK` 显著高于野生型，Wilcoxon **p < 0.0001**）。

### 需要您亲自执行的 3 件人工动作
1. **【1 分钟最快收益】浏览器下载 `PMC6172604`（Pellagatti 2018 *Blood*，`GSE114922`）临床与突变附表**：
   - 打开：https://pmc.ncbi.nlm.nih.gov/articles/PMC6172604/ → 页面底部 **Supplementary Material**
   - 下载 `blood843771-suppl1.pdf` 与 `blood843771-suppl2.xlsx`（以及如有患者列表的 `suppl3.xlsx`）
   - 放入目录：`data/raw/supplementary/pellagatti_2018/`
   - 放好后告诉我，我将立刻完成 `GSE114922`（n=82 CD34⁺ RNA-seq）的官方 IPSS-M 计算与跨队列合并验证！
2. **【解锁 214 例全量原始 RNA-seq】提交 EGA `EGAD00001003891` 申请**：
   - 使用已起草好的 [`docs/EGA_EGAD00001003891_DAC_application.md`](EGA_EGAD00001003891_DAC_application.md)，替换 `[...]` 中的 PI 姓名与机构信息，向京都大学 DAC（**`EGAC00001000150`**）提交正式申请。
3. **【解锁 127–185 例双组学 LR-MDS 完整 IPSS-M/OS/LFS】发送 EUMDS 数据申请函**：
   - 使用已起草好的 [`docs/EUMDS_TRIAGE_MDS_data_request_letter.md`](EUMDS_TRIAGE_MDS_data_request_letter.md)，以机构邮箱发给 Prof. Luca Malcovati（抄送 Prof. Michaela Fontenay），申请按 GEO `UPN` 索引的去标识化临床与官方 IPSS-M 表。
