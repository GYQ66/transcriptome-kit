# 免疫浸润分析常见踩坑与排查（基于四仓库源码实测）

以下条目均对照 `IOBR`、`xCell`、`GSVA`、`omnideconv` 源码核验，脚本已在代码层做硬保护或显式审计。

## 1. 表达尺度错配（最常见致命坑）

- **现象**：把 `log2(TPM+1)` 或 `log2` 芯片矩阵直接塞给 `CIBERSORT` / `EPIC` / `quanTIseq` / `TIMER`，或者把 **raw integer counts** 直接塞给反卷积。
- **源码依据**：
  - `IOBR::deconvo_tme()` 在 `max(eset) < 50` 时发出警告，提示线性反卷积应使用非对数 TPM/FPKM。
  - `EPIC`、`quanTIseq` 求解的是线性空间混合方程 $Y \approx S \cdot w$，对数变换会破坏线性叠加假设；raw counts 未校正基因长度，长基因会严重扭曲细胞权重。
- **本技能处理**：
  - `lib_immune.R` 的 `immune_prepare_expr_for_method()` 逐算法审计尺度并写入 `<prefix>_scale_audit.csv`。
  - 检测到疑似整数 raw counts 时直接停止并提示先转 TPM；检测到负值/中心化矩阵（如 z-score）时拒绝线性反卷积；检测到非负 `log2` 时在 `--allow_unlog=TRUE`（默认）下做 `pmax(2^x - 1, 0)` 并记录审计日志。

## 2. GSVA ≥ 1.50 / 2.x / 3.x API 破坏性变更

- **现象**：旧教程写的 `GSVA::gsva(expr, gsets, method = "ssgsea", ssgsea.norm = TRUE)` 在 Bioconductor 新版 `GSVA`（≥ 1.52）直接报错退出。
- **源码依据**：`GSVA/R/ssgsea.R` 与 `xCell/R/xCell.R:116-128` 已改为参数对象派发：`ssgseaParam()` / `gsvaParam()` → `gsva(param)`。
- **本技能处理**：`immune_run_gsva_compat()` 自动检查 `packageVersion("GSVA") >= "1.50.0"`，新旧版本无缝切换。

## 3. xCell 的三大使用禁区

- **源码依据**：`xCell/README.Md` 与 `xCell/R/xCell.R:107`。
  1. **严禁拆组运行**：xCell 线性校准依赖样本间变异；把 `case` 和 `control` 拆成两次运行会导致结果系统性失真。必须合并全部样本一次跑完。
  2. **重叠基因数 ≥ 5000**：`rawEnrichmentAnalysis()` 要求与 `xCell.data$genes` 交集不少于 5000 个基因，否则直接返回 `-1`。绝不可先筛成 500 个差异基因再跑 xCell！
  3. **禁止画堆叠百分比图或按样本行归一化**：xCell 输出的是富集分（仅可跨样本比较），不是总和为 1 的百分比；`02_immune_compare_plot.R` 已自动禁止为 xCell 输出堆叠比例图。

## 4. CIBERSORT 参数与质量列混淆

- **芯片 vs RNA-seq**：`--arrays=TRUE` 会开启分位数归一化（QN），**仅推荐芯片使用**；RNA-seq TPM 请保持 `--arrays=FALSE`。
- **QC 列混入统计**：CIBERSORT 返回的表末尾带有 `P-value`、`Correlation`、`RMSE` 三列。若不剥离，下游箱线图/相关性热图会把 `RMSE` 当成一种免疫细胞画进去。本技能 `immune_strip_qc_cols()` 会自动将 QC 列分离至 `<prefix>_cibersort_qc.csv`，绝不混入细胞评分表。
- **P 值过滤不静默删样本**：指定 `--cibersort_p_cutoff=0.05` 默认只记录达标标记；只有用户明确指定 `--filter_cibersort_p=TRUE` 才剔除未达标样本，避免样本量悄悄缩水。

## 5. 基因 ID 与物种错配

- 所有内置第一代人类参考（LM22、TIL10、TRef/BRef、xCell、MCP-counter）均要求**唯一、大写 HGNC Gene Symbol**。
- `immune_read_expression()` 自动拦截 Ensembl ID（`ENSG...`）与 Affymetrix 探针名（`*_at` / `AFFX*`），并对疑似小鼠首字母大写符号（如 `Cd8a`）发出显式警告（需先在上游完成鼠→人同源转换，不可直接强跑）。

## 6. TIMER 癌种参数缺失

- `TIMER` 依赖 TCGA 癌种特异性基因集，必须传入 `--indications=<癌种缩写>`（如 `paad`、`brca`、`luad`、`stad`）；非肿瘤样本不建议使用 TIMER。

## 7. omnideconv 的平台与外部运行时约束

- **源码依据**：`omnideconv/CLAUDE.md` 明确指出 CI 仅支持 Ubuntu Linux，Windows 与 macOS 官方不受支持。
- `Scaden` / `AutoGeneS` 依赖 `reticulate` 与 Conda Python 环境；`CIBERSORTx` 依赖 Docker/Apptainer 及 Stanford 授权 token/email。
- `03_omnideconv_sc.R` 在 Windows 下会主动提醒，并在缺包时给出清晰安装指引，不影响 `01_immune_deconv.R` 与 `02_immune_compare_plot.R` 在 Windows/macOS/Linux 的正常使用。

## 8. 多分组 / 缺失值标记导致对照组丢失

- 分组表中的空白、`na`、`N/A`、`NaN`、`?`、`null`、`---`（不区分大小写）均在 `immune_align_groups()` 中统一规范为 `NA`，防止误生成幽灵分组。
- `02_immune_compare_plot.R` 无论 2 组还是 ≥3 组，均将全部有效组别（含 `control`）完整输出至统计表、箱线图、堆叠图和热图注释条。

## 9. Windows 环境与出图注意

- 必须通过 `bash skills/immune-infiltration/scripts/run_immune.sh ...` 启动，以避开中文用户名 `TMP` 损坏、`LC_ALL=C.UTF-8` 路径失效和 POSIX 路径问题。
- 所有图内标题、坐标轴和图例均为纯 ASCII；`pheatmap` 一律用 `pdf(...) ... dev.off()` 包裹，避免 `ggsave` 产出空白 PDF。
- Windows R 退出码 139（段错误）常发生在所有文件写完之后的卸载阶段，判断成败以产物文件为准。
