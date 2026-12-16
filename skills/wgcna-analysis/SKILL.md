---
name: wgcna-analysis
description: 对标准化芯片或 bulk RNA-seq VST 表达矩阵运行 WGCNA，关联明确的分组或临床性状，输出模块、候选 hub 基因及 PDF 图。多队列合并时先完成样本核对与批次矫正。
---

# WGCNA 模块与临床关联

输入为基因 × 样本 CSV，首列是唯一基因 ID；临床 CSV 用 `sample` 列精确匹配表达列。芯片先完成探针注释和对数标准化；counts 先用 bulk-rnaseq-analysis 导出 VST。技术重复先合并或剔除；原始 counts、单细胞细胞矩阵和未注释探针不能直接用于此接口。

分组、临床字段及编码沿用用户已确认的定义。流程验证可以使用公开注释明确的测试对比，并在报告中说明。合并不同疾病、完全混杂的批次与分组，以及猜测患者配对关系，会使关联难以解释。使用 geo-microarray-analysis 的 `03_merge_batches.R` 时，分组网络传入 `--group_file` 保护分组；临床网络如需保留其他跨批次性状，应先在上游设计中保留这些性状，该合并接口目前仅支持保护 group。

```bash
bash <套件根>/skills/wgcna-analysis/scripts/run_wgcna.sh 01_wgcna.R \
  --expr=merged_merged.csv --traits=clinical.csv --categorical=group \
  --adjust=dataset --subject=patient_id --outdir=wgcna_group

# 临床网络常在肿瘤内构建，避免组织差异淹没肿瘤内变化
bash <套件根>/skills/wgcna-analysis/scripts/run_wgcna.sh 01_wgcna.R \
  --expr=merged_tumors.csv --traits=clinical.csv --numeric=age \
  --categorical=sex,grade,stage --adjust=dataset --subject=patient_id \
  --outdir=wgcna_clinical
```

`--subset_col=group --subset_value=tumor` 可限制分析集。`--subject` 用患者 ID 对标准误做聚类修正，处理配对组织；患者 ID 不作为性状。`--adjust` 指定关联模型的协变量（字符列按分类处理），不能恢复上游已删除的生物学信号。未提供 subject 时使用独立样本 OLS，报告需说明独立性假设。

接口默认选变异最大的 3000 个基因，以 Pearson 相关构建 signed network/TOM，每块最多 3000 个基因，最小模块 30，模块合并高度 0.25，固定随机种子。`--top_genes`、`--min_module_size`、`--merge_height` 可以调整；基因筛选使用方差，避免用差异基因预筛引入分组偏倚。样本树供检查，程序不会自动删除离群样本。大量离群值时应在上游核实质量并明确纳入标准。

软阈值选择要求 signed R² ≥ 0.8、平均连接度 ≥ 1；未达标会保存阈值表并停止。检查网络结构后可显式指定 `--power=12` 等探索参数；报告标出实际拟合情况和显式选择原因，不能把未达标的网络称为符合无标度标准。

连续性状用 `--numeric`，分类性状（含二分类或多分类分组，即使原表为 `0`/`1` 编码）用 `--categorical`。分类按字典序水平编码：二分类仅对一个水平建独立检验并在热图中自动补全对照/参考组（不重复计入 BH）；多分类（≥3 个水平）对**全部水平**（含首水平，例如 `control`、`stage=I`、`grade=G1`）逐一输出 one-vs-rest 指标并全部显示在热图中，相关值代表该水平对其余全部水平的对比。顺序性状需先创建用户确认的数值编码再传入。空白、`?`、NA/N/A/NaN/null（不区分大小写）保持缺失，每次检验按实际完整样本计算 n；二分类任一水平不足 5 个样本、完整样本/患者少于 20、常量或混杂设计会记录原因并跳过。时间和事件用于生存分析，含删失的观察时间不应当作普通连续性状解释。

主要产物：`_modules.pdf`、`_soft_threshold.pdf`、`_sample_tree.pdf`、`_module_traits.pdf`；`_module_traits.csv` 含 partial r、回归效应、P、BH q、n、患者数和状态。二分类热图同时显示两组（例如 control/case、normal/tumor），补集组的 r 和效应取相反数，P/q/n 相同，仍只算一个独立检验；多分类热图完整显示全部水平。`_module_traits_heatmap.csv`（及 `_network.rds` 中的 `heatmap_associations`）保存完整展示列，`display_role` 与 `tested_trait` 标明补集及其原始检验；**自定义重绘热图应读取 `_module_traits_heatmap.csv`**，统计汇总和 BH 使用原始 `_module_traits.csv`。`_hub_candidates.csv` 按模块内绝对 kME 排序，属于候选而非经验证的因果 hub。grey 为未分配基因，不做模块关联。BH 校正在本次全部非 grey 模块 × 性状检验上执行；不同组合的模块颜色无对应关系，跨队列结论需另做模块保留验证。`_network.rds`、`_parameters.csv`、`_trait_encoding.csv` 和 `_sessionInfo.txt` 保存复算依据。

依赖：WGCNA、data.table、pheatmap；WGCNA 的 Bioconductor 依赖包括 impute、preprocessCore、GO.db。环境安装见根目录 INSTALL.md。
