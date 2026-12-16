# 免疫浸润方法学与选型指南

本指南综合 **IOBR**、**xCell**、**GSVA** 与 **omnideconv** 四个开源框架的算法原理，帮助针对不同数据形态和生物学问题选择合适组合。

## 1. 两代免疫反卷积架构

### 第一代：基于预构建参考矩阵或 marker 基因集（`01_immune_deconv.R`）

分为两类本质不同的算法：

1. **回归/反卷积类（Deconvolution）**：通过支撑向量回归（ν-SVR）或约束最小二乘（LSEI），将混合表达分解为参考细胞特征矩阵的线性组合。
   - **CIBERSORT**（Newman et al., *Nat Methods* 2015，LM22 参考矩阵）：22 种人类白细胞亚群；相对模式各细胞之和为 1（仅代表**免疫组分内部相对比例**，不能解释为占全组织比例）；绝对模式（`cibersort_abs`）额外放缩为绝对丰度分。
   - **EPIC**（Racle et al., *eLife* 2017，TRef/BRef）：估算免疫细胞 + 基质细胞 + `otherCells`（未表征/肿瘤细胞），在实体瘤中保留未知细胞比例，**可同时进行跨样本与跨细胞类型比较**。
   - **quanTIseq**（Finotello et al., *Genome Med* 2019，TIL10）：面向 RNA-seq TPM，带细胞 mRNA 含量校正（`scale_mrna=TRUE`）并估计 `uncharacterized` 细胞比例，支持跨样本与跨细胞比较。
   - **TIMER**（Li et al., *Genome Biol* 2016）：基于 TCGA 癌种特异性参考估计 6 种核心免疫细胞，需要提供 `--indications`（如 `brca`、`paad`、`stad`）。

2. **基因集富集/marker 打分类（Signature / Enrichment Scoring）**：不求解线性混合方程，而是按预定义 marker 基因集对每个样本独立或联合打分。
   - **xCell**（Aran et al., *Genome Biol* 2017）：基于 ssGSEA + 线性校准 + spillover 补偿，输出 **64 种免疫与基质细胞**以及 `ImmuneScore` / `StromaScore` / `MicroenvironmentScore`。**输出为富集评分而非百分比**，适合跨样本比较，不应用于跨细胞类型比例叠加。
   - **MCP-counter**（Becht et al., *Genome Biol* 2016）：计算 8 种免疫细胞与 2 种基质细胞（内皮、成纤维）高特异性 marker 的几何/算术均值，稳健性极高，适合跨样本比较。
   - **ESTIMATE**（Yoshihara et al., *Nat Commun* 2013）：单样本 ssGSEA 给出 `StromalScore`、`ImmuneScore`、`ESTIMATEScore`（及 Affymetrix 平台下的肿瘤纯度估计）。
   - **IPS**（Charoentong et al., *Cell Rep* 2017）：汇总 MHC、效应细胞（EC）、抑制细胞（SC）、免疫检查点（CP）四维 Z-score 与综合免疫表型分。
   - **GSVA / ssGSEA**（Barbie et al., 2009；Hänzelmann et al., 2013）：允许使用自定义 GMT（如 Charoentong 28 种免疫细胞、文献特定亚群 marker）或 IOBR 内置的 Bindea（24 细胞）/ Danaher / Rooney 基因集，对非肿瘤疾病或特定组织免疫亚群非常灵活。

### 第二代：基于单细胞参考图谱的反卷积（`03_omnideconv_sc.R`）

当研究组织并非标准 PBMC / 常见泛癌实体瘤（例如脑组织、肝脏、特殊炎症微环境或自定义细胞亚群），且用户手头有匹配组织的 scRNA-seq 表达矩阵与细胞注释时，可使用 `omnideconv`：

- **一步法（无需单独建签名矩阵）**：`bayesprism`（贝叶斯联合估计细胞比例与细胞类型特异性表达，抗肿瘤异质性表现突出）、`music`（多受试者加权最小二乘）、`bisque`、`scdc`、`cpm`、`cdseq`。
- **两步法（`build_model` → `deconvolute`，模型可保存复用）**：`dwls`、`scaden`（深度学习，需 Python/reticulate）、`autogenes`（需 Python）、`cibersortx`（需 Docker/Apptainer 与 Stanford token）、`bseqsc`、`momf`、`rectangle`。

## 2. 推荐多算法交叉验证策略

单一算法容易受平台效应、参考矩阵基因缺失和共线性干扰。发表级分析建议组合 2~3 类互补方法：

- **实体瘤 RNA-seq（TPM）**：`cibersort,epic,quantiseq,xcell,estimate`（同时拿到免疫内部比例、含肿瘤细胞的全组织比例、宽谱基质评分与纯度参考）。
- **GEO 芯片标准化矩阵（log2）**：`cibersort,mcpcounter,xcell,estimate`（设置 `--arrays=TRUE`，并让脚本显式审计 `2^x - 1` 转换）。
- **非肿瘤疾病（炎症/自身免疫/代谢）**：优先 `cibersort`（`--tumor=FALSE`）、`xcell`、`mcpcounter`、`ssgsea`（自定义或 Bindea/Danaher 基因集）；避免直接套用癌种限定的 `timer` 或肿瘤专用 `epic --tumor=TRUE`（改用 `--tumor=FALSE` 使用 `BRef` 血液/非瘤参考）。

## 3. 统计检验与解释口径

- **2 组比较**：采用双侧 Wilcoxon 秩和检验（非参数，不依赖正态假设，适合含大量 0 值的 CIBERSORT 比例），同时报告 **rank-biserial 相关系数**（效应方向与大小）、原始 P 值、**BH FDR q 值**及各组样本量、中位数、均值。
- **≥3 组比较**：采用 Kruskal-Wallis 检验 + 效应量 $\varepsilon^2$，并输出全部两两 Wilcoxon 检验与 BH q。**所有组别（含 `control` 对照组）均完整保留在统计表、箱线图和热图中**。
- **候选/hub 基因与免疫细胞关联**：采用 Spearman 秩相关（默认，抗异常值），对本次全部基因 × 细胞组合统一执行 BH 校正。相关性仅提示共变关系，不能直接推断因果调控。
