# Beyond IPSS-M：公开 MDS 基准与多组学数据集 IPSS-M 字段完整性核查报告

> **核查日期**：2026-12-10  
> **工作区**：`c:\Users\guoch\OneDrive\01-研究\2026-27 beyond IPSSM`  
> **核查依据**：官方 [`papaemmelab/ipssm`](https://github.com/papaemmelab/ipssm) R 包 `R/IPSSMread.R`、`R/IPSSMprocess.R` 与 `R/IPSSMmain.R` 规定的 **41 项标准输入变量**，以及本工作区实测拉取的原始数据表、GEO SOFT 元数据与 PMC 正文数据可用性声明。  
> **原始核查结果表**：[`results/ipssm_field_audit_matrix.csv`](../results/ipssm_field_audit_matrix.csv) | [`results/ipssm_audit_detailed.json`](../results/ipssm_audit_detailed.json)

---

## 一、核心结论速览（Executive Summary）

经过实际拉取、解析和逐变量定量比对，得到 **5 条关键实证发现**：

1. **官方基准队列已完整就位（41/41 完整）**：已从 `papaemmelab/IPSSMstudy` 完整拉取 IPSS-M 开发队列 **2,957 例**（`df_clinical.tsv`、`df_mut.tsv` [130 基因/等位状态]、`df_cna.tsv` [305 项核型]、`maf.tsv` [9,254 条带 VAF 变异]）及官方 R 计算包源码，可直接作为标准三要素基线与重校准基准。
2. **意外收获——最接近完整 IPSS-M 的“开箱即用”多组学队列竟是 Shiozawa/Ogawa 2017 BMMNC 子集（36/41 完整 + 1 部分，全部已在本地）**：
   - 在 `Karimi-Lab/MDS_MOFA` 仓库中直接拉取到了 **Shiozawa et al. (*Blood* 2017, Pavia 队列)** 完整的 **214 例临床与生存表**（`MDS_Ogawa_Clinical_info.xlsx`）、**882 条突变记录**（`MDS_Ogawa_genotype.txt`），以及 **94 例 BMMNC（含 77 例纯 MDS）** 的 **191 列基因型/拷贝数/17p-UPD 矩阵 + 65 项预计算 RNA-seq 免疫/衰老/细胞组分得分 + 67 项逆转录转座子（TE）表达特征**。
   - 该 94 例集合完整包含 **15/15 全部主效应基因（含 `MLL_PTD` 和 `FLT3_ITD`！）**、**12/15 残差基因**、**`17p_UPD` + `17p_Deletion`（可判定 `TP53loh`！）** 及 **100% 完整 LFS/Death/AML 生存结局**；仅缺 `TP53maxvaf`、`complex` 显式标签（可用 ≥3 CNAs 近似）和 3 个罕见残差基因（`BCORL1`、`ETNK1`、`GNB1`）。若需原始全基因 RNA-seq 计数矩阵（214 例：100 CD34⁺ + 165 BMMNC），需向 EGA 申请 `EGAD00001003891`。
3. **完全零门槛全公开的“芯片 + 突变 + 临床 + 生存”队列：Gerstung 2015 (`GSE58831`，29/41 完整 + 3 部分/可推导)**：
   - 已从 Europe PMC 完整提取 `ncomms6901-s2.xlsx`（90 列）。但**实测发现一个重要缩水**：虽然芯片有 159 例 MDS，但**同时具备芯片 + 靶向测序（`PDID` 非空）的仅有 124 例**（且 `BM_blasts_pct` 缺失 11.3%）。
   - 该队列有 14/15 主效应基因、9/15 残差基因及完整 ISCN 核型字符串（可自行解析 5 级 `CYTO_IPSSR`），但**缺失高权重变量 `MLL_PTD`（β=0.798）以及 `TP53` 多重打击所需字段（无 VAF、无 cnLOH、TP53 仅二分类 0/1）**，计算 IPSS-M 时必须做严格缺失插补与敏感性分析。
4. **TRIAGE-MDS 2025 (`GSE220518` + `GSE256394`) 与 Pellagatti 2018 (`GSE114922`) 的 GEO 元数据均无法直接计算 IPSS-M（GEO 仅含 3/41 变量）**：
   - **TRIAGE-MDS 2025 (*HemaSphere* 2025, PMC11754767)**：实测 UPN 交叉匹配证实，**185 例 LR-MDS RNA-seq (`GSE220518`) 与 175 例 EPIC 850K 甲基化 (`GSE256394`) 之间共有 127 例双组学配对患者**（并集 233 例）。同时捕获了一处 **GEO 标注错误**：`GSE220518` 样本级字段 `char_cell_line` 误填为 `CD34+`，但 Series 描述与论文 Methods 明确为 **BMMNC**！GEO 仅公开 `SF3B1/SRSF2/U2AF1` 与二分类进展（`MDS` vs `MDSp`），完整临床与 55 基因 IPSS-M 数据按论文声明需向 **EUMDS（Luca Malcovati）** 提出去标识化数据申请（并建议通过浏览器检查 PMC 附表 `HEM3-9-e70073-s001.xlsx`–`s011.xlsx`）。
   - **Pellagatti 2018 (`GSE114922`, PMC6172604)**：GEO 含 **82 例 MDS + 8 例健康对照 CD34⁺ RNA-seq**（外加 41 例系别前体细胞）及公开 Count/CPM/TPM 矩阵，但 GEO 仅标注 4 个剪接因子（`SF3B1/SRSF2/U2AF1/ZRSR2`）。通过 `Karimi-Lab/MDS_MOFA` 脚本及 PMC11754767/PMC6172604 正文证实，完整临床（`Age/Hb/WBC/Neut/Plt/Blast%/Sex/OS`）与靶向 NGS 突变位于论文 **Supplemental Tables 1–2（`PMC6172604` 附表 `blood843771-suppl1.pdf` / `suppl2–10.xlsx`）**，需通过浏览器手动下载后并表。
5. **跨队列隐性患者重叠（Data Leakage）实证预警**：
   - **显式重叠**：`GSE58831`（159 例 MDS）中 **116 例（73.0%）** 与 `GSE19429` 重叠，**124 例（78.0%，即 100% 的已测序样本）** 来自 Papaemmanuil *Blood* 2013。
   - **匿名 ID 下的指纹穿透实证**：尽管 `IPSSMstudy`（2,957 例）已将患者 ID 匿名化为 `E-H-xxxxxx`，但利用 `Sex + Age(±1岁) + HB(±0.15) + PLT(±1) + BM_BLAST(±0.5) + 5核心基因(SF3B1/SRSF2/ASXL1/TET2/TP53)` 严格指纹比对，仍直接锁定：
     - **Shiozawa 2017 (206 例完整指纹) 至少有 26 例（12.6%）与 `IPSSMstudy`（集中在 `E-H-100xxx` Pavia 区块）完全一致**（其中 BMMNC94 子集至少 7/91 = 7.7%）；
     - **Gerstung 2015 (106 例完整指纹) 至少有 9 例（8.5%）与 `IPSSMstudy`（集中在 `E-H-116xxx` 区块）完全一致**。
     - **重要警示**：在构建新模型时，**严禁将 `IPSSMstudy` 作为训练集、同时将未去重的 Gerstung/Shiozawa 直接当“完全独立外部验证集”**；评估时必须先按指纹剔除重叠病例，或采用固定 IPSS-M 权重 + 嵌套交叉验证评估新组学增量。

---

## 二、官方 IPSS-M 41 项标准输入规范（基准对照）

依据 [`papaemmelab/ipssm/R/IPSSMread.R`](../data/raw/ipssm_benchmark/ipssm_pkg/R/IPSSMread.R) 与 [`R/IPSSMmain.R`](../data/raw/ipssm_benchmark/ipssm_pkg/R/IPSSMmain.R)：

| 维度 | 数量 | 具体变量清单 | 关键处理逻辑与高权重说明 |
| :--- | :---: | :--- | :--- |
| **临床连续变量** | 3 | `HB` (g/dL), `PLT` (G/L), `BM_BLAST` (%) | `HB` 截断 [4,20] (β=-0.171)；`PLT` 上限 250 除 100 (β=-0.222)；`BM_BLAST` 上限 20 除 5 (β=0.352) |
| **细胞遗传学** | 5 | `CYTO_IPSSR` (5 级), `del5q`, `del7_7q`, `del17_17p`, `complex` | `CYTO_IPSSR` 编码 0–4 (β=0.287)；`del5q/del7_7q/complex` 决定 `SF3B1_5q` (β=0.504)；`del17_17p` 用于推导 `TP53loh` |
| **TP53 等位状态** | 3 | `TP53mut` (`0`/`1`/`2 or more`), `TP53maxvaf` (0–1), `TP53loh` (0/1) | `TP53mut="2 or more"` 或 `(TP53mut="1" 且 TP53loh=1 / TP53maxvaf>0.55 / del17_17p=1)` → **`TP53multi=1`（全模型最高权重 β=1.180！）** |
| **主效应基因** | 15 | `MLL_PTD`, `FLT3`, `ASXL1`, `CBL`, `DNMT3A`, `ETV6`, `EZH2`, `IDH2`, `KRAS`, `NPM1`, `NRAS`, `RUNX1`, `SF3B1`, `SRSF2`, `U2AF1` | `FLT3` 与 `MLL_PTD` 并列第二高基因权重（**β=0.798**）；`SF3B1` 结合 5q 及 6 个共突变（`SRSF2/STAG2/BCOR/BCORL1/RUNX1/NRAS`）拆分为 `SF3B1_5q` 与 `SF3B1_alpha` |
| **残差效应基因** | 15 | `BCOR`, `BCORL1`, `CEBPA`, `ETNK1`, `GATA2`, `GNB1`, `IDH1`, `NF1`, `PHF6`, `PPM1D`, `PRPF8`, `PTPN11`, `SETBP1`, `STAG2`, `WT1` | 计算 `nRes2 = min(突变数, 2)` (β=0.231)；官方包 `calculateNres2` 支持部分基因缺测时的 best/mean/worst 区间估算 |

---

## 三、各队列 IPSS-M 41 项字段完整性与多组学可用性对比总表

| 队列 | 样本量（有效配对） | 额外组学与细胞类型 | 临床 (3) | 核型 (5) | TP53状态 (3) | 主基因 (15) | 残差基因 (15) | **IPSS-M 合计 (41)** | 生存终点 | **当下可直接计算 IPSS-M？** |
| :--- | :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :--- | :--- |
| **IPSSMstudy 基准集** (`papaemmelab/IPSSMstudy`) | **2,957**（原发 2,641 / s/t-MDS 234） | 无（纯 DNA 靶向 + CNACS） | **3/3** | **5/5** | **3/3** | **15/15** | **15/15** | **41/41** | OS (95.1%), LFS (88.5%), AMLt (89.0%) | **完全可算（自带官方分值）** |
| **Shiozawa 2017 BMMNC94** (`Karimi-Lab/MDS_MOFA` 公开子集) | **94**（纯 MDS 77, CMML 11, AML-MDS 6） | **BMMNC**：65 项 RNA-seq 免疫/衰老/反卷积得分 + 67 项 TE（**已本地下载**）；原始 RNA-seq 在 EGA `EGAD00001003891` | **3/3** | **4/5** +1部分 | **2/3**（含 `17p_UPD`！） | **15/15**（含 `MLL_PTD`！） | **12/15** | **36/41** (+1部分) | LFS/Death/AML (100%) | **极高可行性（可立即跑通！）**，仅缺 VAF、显式 complex 与 3 罕见残差基因 |
| **Shiozawa 2017 Full 214** (`MDS_Ogawa_Clinical_info.xlsx` + EGA) | **214**（纯 MDS 152；CD34⁺ n=100, BMMNC n=165） | **Bulk RNA-seq**（需 EGA `EGAS00001002346` / `EGAD00001003891` 受控申请） | **3/3** | **1/5** +3部分 | **1/3** +1部分 | **14/15** | **12/15** | **31/41** (+4部分) | OS/LFS/EFS (100%) | **高可行性**（补齐 Shiozawa 原文附表核型列 + 申请 EGA RNA-seq 后即可全量建模） |
| **Gerstung 2015 (`GSE58831`)** (`ncomms6901-s2.xlsx`) | **159 MDS**（其中 **124 例**同时有芯片+测序；+17 对照） | **CD34⁺ 表达芯片**（Affymetrix GPL570，GEO 公开） | **3/3** (Blast 88.7%) | **3/5** +2可推 | **0/3** +1部分 | **14/15**（缺 `MLL_PTD`） | **9/15** | **29/41** (+3部分) | OS (99.2%), AML 状态 (92.7%, 时间仅 11.3%) | **中等可行性（可立即跑通原型）**，需解析 ISCN 核型并处理 `MLL_PTD` 与 `TP53` 多重打击缺测 |
| **Pellagatti 2018 (`GSE114922`)** | **82 MDS** + 8 对照 CD34⁺（+41 前体） | **CD34⁺ Bulk RNA-seq**（Count/CPM/TPM GEO 公开；65 项 MOFA 得分已本地下载） | **0/3** *(PMC 附表有)* | **0/5** *(PMC 附表有)* | **0/3** | **3/15** *(PMC 附表有更多)* | **0/15** *(PMC 附表有更多)* | **GEO: 3/41** *(补 PMC 附表可大幅提升)* | GEO 无 *(PMC 附表有 OS)* | **需先浏览器下载 `PMC6172604` Supplemental Tables 1–2** 后二次核查 |
| **TRIAGE-MDS 2025 (`GSE220518` + `GSE256394`)** | **185 RNA-seq / 175 甲基化**（**127 例双组学配对**，全部 LR-MDS） | **BMMNC**（GEO 误标 CD34⁺）Bulk RNA-seq + **EPIC 850K 甲基化**（GEO 公开） | **0/3** *(EUMDS 受控)* | **0/5** *(EUMDS 受控)* | **0/3** | **3/15** *(论文测了 55 基因算 IPSS-M)* | **0/15** | **GEO: 3/41** | GEO 仅二分类 `MDS` vs `MDSp`（进展） | **GEO 仅可做进展二分类验证；算 IPSS-M 需检查 `PMC11754767` s001–s011.xlsx 并向 EUMDS 申请临床表** |
| **Pellagatti 2010 (`GSE19429`)** | **183 MDS** + 17 对照 | CD34⁺ 芯片（**与 `GSE58831` 重叠 116 例！**） | 0/3 | 1/5 +1部分 | 0/3 | 0/15 | 0/15 | **1/41** (+1部分) | 有（`gse19429_survival.csv`） | **不可算 IPSS-M**，且高度重叠于 `GSE58831`，仅适合作为纯转录组特征外部验证 |
| **Cabezón 2021 (`GSE152710`)** | **73 基线**（48 高危 MDS + 25 sAML）+ 纵向共 166 样本 | 骨髓 **450K DNA 甲基化**（GEO 公开） | 0/3 | 0/5 | 0/3 | 0/15 | 0/15 | **GEO: 0/41** | GEO 仅 AZA 疗效 YES/NO | **不可算 IPSS-M**，仅适合作为高危 MDS/AZA 疗效甲基化特征验证 |

---

## 四、重点队列逐一深度核查细节与关键缺口评估

### 1. `Shiozawa_2017_BMMNC94`（最值得立刻动手的“低门槛高完整度”队列）
- **本地已就位文件**：
  - 临床：[`data/processed/audit_tables/shiozawa_bmmnc94_clinical.csv`](../data/processed/audit_tables/shiozawa_bmmnc94_clinical.csv)（及全量 214 例 [`MDS_Ogawa_Clinical_info.xlsx`](../data/raw/github/Karimi-Lab__MDS_MOFA/Data/MDS_Ogawa_Clinical_info.xlsx)）
  - 基因型/核型/UPD：[`data/processed/audit_tables/shiozawa_bmmnc94_genotype.csv`](../data/processed/audit_tables/shiozawa_bmmnc94_genotype.csv)（191 列，含突变类型、`5q_Deletion`、`7/7q_Deletion`、`17p_Deletion`、`17p_UPD`、`MLL_PTD`、`FLT3_ITD`）
  - 转录组衍生特征：[`data/processed/audit_tables/shiozawa_bmmnc94_transcriptome_scores.csv`](../data/processed/audit_tables/shiozawa_bmmnc94_transcriptome_scores.csv)（65 项免疫/衰老/细胞组分得分）+ `MDS_BMMNC_TE_df_newCat.Rda`（67 项 TE）
- **缺口评估**：
  - 缺 `TP53maxvaf`（但该 94 例中仅有 2 例 `TP53` 突变，且具备 `17p_UPD` + `17p_Deletion` 可直接判定 `TP53loh`，**对 IPSS-M 分值影响极微**）；
  - 缺显式 `complex` 标志（可用 41 列染色体臂 CNA 计数 ≥3 近似，仅影响极少数合并 `SF3B1 + del5q` 的病例）；
  - 缺 3 个极低频残差基因 `BCORL1`、`ETNK1`、`GNB1`（传入 `NA` 给官方 `ipssm` 包即可规范处理）；
  - **注意亚型过滤**：94 例中含 11 例 `CMML-1`、6 例 `AML-MDS`、4 例 `RARS-T`，需区分 **纯 MDS（n=77）** 与全队列敏感性分析；
  - **注意去重**：与 `IPSSMstudy` 至少有 **7 例**完全指纹重叠（全量 214 例中至少 **26 例**）。

### 2. `Gerstung_2015_GSE58831`（最易获取原始表达矩阵的全公开队列）
- **本地已就位文件**：[`data/raw/supplementary/gerstung_2015/ncomms6901-s2.xlsx`](../data/raw/supplementary/gerstung_2015/ncomms6901-s2.xlsx) + [`data/raw/geo/GSE58831_gsm_metadata.csv`](../data/raw/geo/GSE58831_gsm_metadata.csv)
- **缺口评估（相对 Shiozawa 更大，必须谨慎）**：
  - **有效配对样本量为 124 例**（非 159 例），其中 `BM_blasts_pct` 缺失 11.3%（仅 110 例有骨髓原始细胞）；
  - **高权重缺失项**：缺 `MLL_PTD`（β=0.798），缺 `TP53` 突变次数/VAF/cnLOH（6 例 `TP53+` 仅知二分类 0/1 与 `abn.17`），且有 6 个残差基因未出现在 43 基因附表列中（`BCORL1`、`ETNK1`、`GNB1`、`PPM1D`、`PRPF8`、`SETBP1`）；
  - `CYTO_IPSSR` 需写脚本从 `Karyotype` 原始 ISCN 字符串（非缺失率 94.4%）精确解析为 5 级分类；
  - 生存终点 `Survival_days` 完整（99.2%），但 `AML_progression_days` 仅 11.3%（大多仅记录发生进展者日期，未进展者需用 `Survival_days` 截尾构造 LFS）；
  - **严格独立性警告**：116/159 重叠于 `GSE19429`，124/124 来自 Papaemmanuil 2013，且至少 9/106（8.5%）与 `IPSSMstudy` 指纹完全匹配。

### 3. `Pellagatti_2018_GSE114922` 与 `TRIAGE-MDS_2025`（浏览器手动补充清单）
因 NCBI PMC `/bin/` 附件接口启用了浏览器交互式下载跳转页（`Preparing to download...`），脚本遵守规范未绕过该限制。若您决定纳入这两个队列，可直接在浏览器中下载以下附件放入对应目录，后续脚本可直接自动解析：

| 队列 | PMC 页面链接 | 重点检查附件 | 预期补充内容 |
| :--- | :--- | :--- | :--- |
| **Pellagatti 2018 (`GSE114922`)** | https://pmc.ncbi.nlm.nih.gov/articles/PMC6172604/ | `blood843771-suppl1.pdf`、`suppl2.xlsx`–`suppl10.xlsx` | Supplemental Tables 1–3：82 例 CD34⁺ MDS 的临床血象、原始细胞、核型、靶向 NGS 突变与 OS 随访（放至 `data/raw/supplementary/pellagatti_2018/`） |
| **TRIAGE-MDS 2025 (`GSE220518` + `GSE256394`)** | https://pmc.ncbi.nlm.nih.gov/articles/PMC11754767/ | `HEM3-9-e70073-s001.xlsx`–`s011.xlsx`、`s012.docx` | 核查是否含个体级 55 基因突变/IPSS-M/聚类标签（放至 `data/raw/supplementary/triage_mds_2025/`）；若仅含汇总表，则需按论文声明联系 Luca Malcovati 申请 EUMDS 去标识化临床表 |

---

## 五、下一步行动建议（立即可执行的 3 个选项）

1. **立刻用本地数据跑通第一版“IPSS-M 基线 + 转录组特征增量”原型验证（零等待）**：
   - 在 **Shiozawa BMMNC94**（36/41 变量，已有 65 项免疫/衰老/细胞组分得分 + 67 项 TE）与 **Gerstung 2015 (`GSE58831`, n=124)** 上，调用本机 `R 4.6.2` + 官方 `papaemmelab/ipssm` 计算标准 IPSS-M（`best/mean/worst` 场景），实测当前 IPSS-M 在这两个队列上的 C-index，并检验低维转录组生物特征叠加后的 **ΔC-index / NRI / IDI**（同时剔除与 `IPSSMstudy` 重叠的指纹病例做严格敏感性检验）。
2. **补齐 `GSE114922`（n=82）与 `TRIAGE-MDS`（n=127 双组学配对）的临床/突变附表**：
   - 您从浏览器下载上述 `PMC6172604` 与 `PMC11754767` 的 Excel 附表放入 `data/raw/supplementary/` 后，我立即将其接入自动化核查与 IPSS-M 计算流水线，并从 GEO 拉取 `GSE114922_Count_table.txt.gz`、`GSE220518_count_MDS.tar.gz`、`GSE256394_BMIQ_all.tsv.gz`。
3. **同步启动大样本受控队列申请（解决公开 RNA-seq 样本量瓶颈）**：
   - 并行准备 **EGA `EGAD00001003891`**（解锁 Shiozawa 全量 214 例原始 RNA-seq）与 **NIH dbGaP `phs002714` + `phs004357`**（National MDS Study ~1,685–1,750 例前瞻性独立临床 + 核型 + NGS/WGS + 数字骨髓病理切片）的 Data Use Statement 申请材料。
