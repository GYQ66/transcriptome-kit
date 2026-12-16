---
name: immune-infiltration
description: 对 bulk 转录组（芯片标准化矩阵或 RNA-seq TPM/FPKM/对数表达）开展免疫浸润与肿瘤微环境（TME）分析，统一衔接 IOBR（CIBERSORT / CIBERSORT_abs / EPIC / quanTIseq / MCPcounter / ESTIMATE / IPS / TIMER）、xCell（64 种免疫与基质细胞）、GSVA（ssGSEA / GSVA 自定义免疫基因集，自动兼容 GSVA >= 1.50 新 API）以及 omnideconv（单细胞参考的第二代反卷积），并输出全分组（含 control 与多分组）统计检验、箱线图、构成堆叠图、Z-score 热图及候选/hub 基因-免疫细胞相关性图。当用户提到 免疫浸润 / immune infiltration / TME / 肿瘤微环境 / 免疫细胞比例 / 反卷积 / deconvolution / CIBERSORT / xCell / MCPcounter / EPIC / quanTIseq / ESTIMATE / TIMER / IPS / ssGSEA / IOBR / omnideconv / 免疫微环境热图 / 免疫细胞箱线图 / 基因与免疫细胞相关性 时使用。
---

# 免疫浸润与肿瘤微环境（TME）分析

本技能将四大开源免疫浸润引擎统一为三步可复现 CLI，并严格守住**尺度审计、基因 ID 校验、全分组展示与统计口径边界**：

| 引擎 | 对应脚本 | 核心能力 | 适用场景 |
|---|---|---|---|
| **IOBR** | `01_immune_deconv.R` | `cibersort` / `cibersort_abs` / `epic` / `quantiseq` / `mcpcounter` / `xcell` / `estimate` / `ips` / `timer` | 常规 bulk 芯片或 RNA-seq 免疫浸润多算法交叉验证 |
| **xCell** | `01_immune_deconv.R` | 64 种免疫与基质细胞富集评分（自动优先原生 `xCell`，缺包回退 `IOBR`） | 探索宽谱免疫+基质微环境（需 ≥5000 重叠基因、全组联合运行） |
| **GSVA** | `01_immune_deconv.R` | `ssgsea` / `gsva`（自动兼容 GSVA ≥1.50 `ssgseaParam`/`gsvaParam` 与旧版 API） | 自定义免疫 marker GMT（如 Charoentong 28 细胞）或 IOBR 免疫基因集（Bindea/Danaher/Rooney） |
| **omnideconv** | `03_omnideconv_sc.R` | 第二代单细胞参考反卷积（`bayesprism` / `bisque` / `dwls` / `music` / `scdc` / `scaden` / `cibersortx` 等） | 拥有匹配组织 scRNA-seq 参考图谱时（推荐 Linux 环境） |

## 选算法速查（先确认数据类型再跑）

| 方法 | 细胞/指标数 | 要求尺度 | 输出含义 | 跨样本比较 | 跨细胞比较 | 堆叠比例图 |
|---|---|---|---|---|---|---|
| `cibersort` | 22 种免疫细胞 | **非负线性**（TPM/非对数芯片） | 免疫细胞内部相对比例（和=1） | 可 | 仅限免疫组分内 | **允许** |
| `cibersort_abs` | 22 种免疫细胞 | **非负线性** | 绝对丰度评分 | 可 | 谨慎 | 禁止 |
| `epic` | 7 种细胞 + otherCells | **非负线性**（TPM/FPKM） | 含未知/肿瘤细胞的全组织比例 | 可 | 可 | **允许** |
| `quantiseq` | 10 种免疫细胞 + uncharacterized | **非负线性**（TPM/芯片） | 全组织细胞比例 | 可 | 可 | **允许** |
| `timer` | 6 种主要免疫细胞 | **非负线性**（需 `--indications` 癌种） | 癌种校正免疫丰度 | 可 | 禁止 | 禁止 |
| `xcell` | 64 种免疫+基质 + 3 综合分 | 非负（基于样本内排序，log2/线性等价） | 富集评分（**非百分比**） | **可** | **禁止** | **禁止** |
| `mcpcounter` | 8 免疫 + 2 基质细胞 | 对数表达（log2） | marker 均值丰度 | **可** | **禁止** | 禁止 |
| `estimate` | Stromal / Immune / ESTIMATE | 对数表达（log2） | 基质与免疫综合打分 | **可** | — | 禁止 |
| `ips` | 4 免疫表型 + IPS | 对数表达（log2） | 免疫原性评分 | **可** | — | 禁止 |
| `ssgsea` / `gsva` | 取决于 GMT / 基因集 | 对数表达（log2） | 单样本通路/细胞富集评分 | **可** | **禁止** | 禁止 |

> **关键规则**：
> 1. **禁止直接传入 raw counts** 给线性反卷积方法（`cibersort`/`epic`/`quantiseq`/`timer`）。脚本会自动检测整数 counts 并报错拦截；请先用上游流程（如 `IOBR::count2tpm()` 或基因长度标准化）导出 **TPM / FPKM**。
> 2. **基因 ID 必须为唯一人类大写 HGNC Symbol**（自动拒绝 Ensembl `ENSG...`、Affymetrix 探针 `*_at`、重复基因及含 `NA`/`Inf` 矩阵；小鼠需先在上游完成同源基因转换）。
> 3. **xCell 必须将全部对照/处理组放在同一个矩阵里一次运行**，绝不可拆开 `control` 与 `case` 分别运行。
> 4. **分组由用户确认，且统计与出图始终保留全部组别（含 `control` 与 ≥3 组）**；图内文字一律 ASCII。

## 标准三步工作流

### ① 计算免疫浸润矩阵（`01_immune_deconv.R`）

```bash
SK="<套件根>/skills/immune-infiltration/scripts"

# 例 A：芯片标准化矩阵（log2 尺度；脚本自动审计尺度并对线性算法做 2^x - 1 转换）
bash "$SK/run_immune.sh" 01_immune_deconv.R \
  --expr=./out/GSE62452.csv \
  --methods=cibersort,xcell,mcpcounter,estimate \
  --arrays=TRUE --tumor=TRUE --perm=1000 \
  --outdir=./immune_out --prefix=GSE62452

# 例 B：bulk RNA-seq TPM 矩阵 + ssGSEA（自定义免疫 GMT 或 IOBR 内置 Bindea 24 细胞）
bash "$SK/run_immune.sh" 01_immune_deconv.R \
  --expr=./data/cohort_TPM.csv \
  --methods=cibersort,epic,quantiseq,ssgsea \
  --arrays=FALSE --tumor=TRUE --iobr_sig_group=bindea \
  --outdir=./immune_out --prefix=cohort
```

> 若使用自有免疫 marker GMT（如 Charoentong 28 免疫细胞），将 `--iobr_sig_group=bindea` 替换为 `--gmt=./immune_28.gmt`。
> 若要记录 CIBERSORT 置换 P 值达标情况，加 `--cibersort_p_cutoff=0.05`（默认仅在 `*_cibersort_qc.csv` 标注 `pass_p_cutoff`，不静默删样本；需用户确认后再加 `--filter_cibersort_p=TRUE`）。

### ② 分组统计检验、可视化与关键基因相关性（`02_immune_compare_plot.R`）

```bash
bash "$SK/run_immune.sh" 02_immune_compare_plot.R \
  --scores=./immune_out/GSE62452_cibersort_scores.csv \
  --group_file=./group.csv --sample_col=sample --group_col=group \
  --group_order=control,case \
  --expr=./out/GSE62452.csv --genes=ECT2,S100A10,CD8A \
  --outdir=./immune_plots --prefix=GSE62452_cibersort
```

- **2 组**：Wilcoxon 秩和检验 + rank-biserial 效应量 + BH q，同时输出各组 n / 中位数 / 均值。
- **≥3 组**：Kruskal-Wallis 整体检验 + 全部两两 Wilcoxon 检验（BH q），箱线图与热图完整展示全部组别（不遗漏 `control`）。
- **堆叠比例图保护**：仅对组分比例类方法（`cibersort`、`epic`、`quantiseq`、`omnideconv`）生成 `_barplot.pdf`；富集评分类方法（`xcell`/`ssgsea`/`mcpcounter`/`estimate`/`ips`）自动跳过并打印原因。
- **串联上游枢纽基因**：传入 `--expr` 与 `--genes`（可来自 `geo-microarray-analysis` / `bulk-rnaseq-analysis` 的 DEG、`wgcna-analysis` 的 `_hub_candidates.csv` 或 `string-ppi-network` 的核心节点），自动计算 Spearman 相关性与 BH q 并绘制基因-免疫细胞相关热图。

### ③ 可选：单细胞参考的第二代反卷积（`03_omnideconv_sc.R`）

当用户具备匹配组织的 scRNA-seq 表达矩阵与细胞类型注释时（推荐 Linux 环境）：

```bash
bash "$SK/run_immune.sh" 03_omnideconv_sc.R \
  --expr=./data/bulk_counts.csv \
  --sc_expr=./data/sc_ref.rds --sc_meta=./data/sc_meta.csv \
  --cell_id_col=cell --cell_col=cell_type \
  --method=bayesprism --outdir=./omni_out --prefix=cohort
```

输出 `<prefix>_<method>_scores.csv` 与第 ② 步 `02_immune_compare_plot.R` 无缝衔接。

## 主要产物

| 文件 | 来源 | 内容 |
|---|---|---|
| `<prefix>_<method>_scores.csv` | 01 / 03 | 逐算法样本 × 免疫细胞评分表（已剥离 CIBERSORT QC 列） |
| `<prefix>_all_scores.csv` | 01 | 多算法合并评分总表（列名带算法后缀） |
| `<prefix>_cibersort_qc.csv` | 01 | CIBERSORT 样本级 `P-value` / `Correlation` / `RMSE` 质量表 |
| `<prefix>_scale_audit.csv` | 01 | 表达尺度自动探测与各算法转换审计表 |
| `<prefix>_group_stats.csv` / `_group_pairwise.csv` | 02 | 全分组统计检验表（含各组 n / median / mean、P、BH q） |
| `<prefix>_boxplot.pdf` | 02 | 全分组免疫浸润箱线图 + 散点 + 显著性星号 |
| `<prefix>_barplot.pdf` | 02 | 分组堆叠比例图（仅组分比例算法输出） |
| `<prefix>_heatmap.pdf` | 02 | 样本 × 免疫细胞 Z-score 热图（带全分组顶部注释条） |
| `<prefix>_cell_cor.csv` / `_cell_cor_heatmap.pdf` | 02 | 免疫细胞间相关性矩阵与热图 |
| `<prefix>_gene_immune_cor.csv` / `_gene_immune_cor.pdf` | 02 | 候选/hub 基因与免疫细胞相关性表与热图 |
| `<prefix>_parameters.csv` / `_sessionInfo.txt` | 01 / 03 | 参数快照与 R/包版本复算依据 |

## 依赖与参考文档

- 核心 R 包：`IOBR`（GitHub `IOBR/IOBR`）、`GSVA`（Bioconductor）、`xCell`（可选，GitHub `dviraran/xCell`）、`e1071`、`ggplot2`、`pheatmap`、`data.table`；单细胞参考模式可选 `omnideconv`（Linux，GitHub `omnideconv/omnideconv`）。安装命令见根目录 `INSTALL.md`。
- 方法学原理与选型细节见 `references/methodology.md`；常见踩坑与排查见 `references/pitfalls.md`。
