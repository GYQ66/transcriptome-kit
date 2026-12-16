---
name: transcriptome-kit
description: GEO 转录组分析入口：按 GSE 编号引导下载表达和临床样本信息，准备分组并分流至芯片或 bulk RNA-seq counts 差异分析，再连接富集（ORA/GSEA）、生存、PPI 蛋白互作网络、WGCNA 共表达、免疫浸润及交集分析。用户提到 GSE 分析、RNA-seq counts、GEO 下载链接、WGCNA、免疫浸润或 bulk 转录组流程时使用。
---

# Bulk RNA 转录组分析套件（总控）

本目录是技能套件的**总控入口 + 流水线编排说明**。每个子技能的完整用法见
`skills/<名称>/SKILL.md`；本文件只回答三个问题：**整体流程怎么走、每步用谁、
步骤之间怎么交接**。

## 套件地图

| 子技能 | 在流水线里的角色 | 关键输入 → 产出 |
|---|---|---|
| `geo-data-guide` | ① GEO 表达及临床样本信息下载指引、样本匹配、分组模板 | GSE 或本地数据 → 下载链接、临床表、匹配报告、分组表 |
| `geo-microarray-analysis` | ② 芯片探针注释、标准化、limma 差异分析；可选多数据集合并 | 芯片数据 → 标准化矩阵、`_DEG.csv`、`_all.csv` |
| `bulk-rnaseq-analysis` | ② 原始基因 counts 的 DESeq2 差异分析 | counts + 已确认样本信息 → `_DEG.csv`、`_all.csv`、VST 矩阵 |
| `enrichment-analysis` | ③ 功能解读：ORA + GSEA + 功能归纳 + 美化主图 | `_DEG.csv` / `_all.csv` → 富集表 + 图 |
| `msigdb-pathway-gene-lookup` | 通路↔基因双向检索（离线，纯 Python） | 通路名/基因名 → 基因列表 / 参与通路 |
| `survival-km-analysis` | ④ 临床关联：KM 生存曲线（常规 → 最佳阈值两级策略） | 表达矩阵 + 临床表 → KM 图 + 决策文件 |
| `string-ppi-network` | ⑤ 蛋白互作网络（三格式输出 + 交互式布局编辑器） | 差异基因（可带 logFC） → PPI 网络图 |
| `wgcna-analysis` | ⑤ 共表达模块与分组/临床性状关联 | 标准化或 VST 矩阵 + 样本临床表 → 模块、关联表、候选 hub、PDF |
| `immune-infiltration` | ⑤ 免疫浸润与肿瘤微环境（IOBR / xCell / GSVA / omnideconv） | 标准化/TPM 表达矩阵 + 分组表（+ 可选候选基因） → 细胞浸润评分、分组统计、箱线/热图/相关性图 |
| `venn-diagram` | ⑥ 汇总交集图（2~5 集合，组名必须用户确认） | 基因列表 → 韦恩图 + 各区交集表 |

## 标准流水线（按需取用，不必全跑）

```
GSE 编号或本地表达矩阵 + 临床／样本信息
   │   geo-data-guide 核验文件目录，分别引导获取表达数据和临床信息
   │   核对表达样本列与 GSM／样本名的对应关系，生成分组候选和模板
   ▼
① geo-data-guide prepare                         临床表 + 样本匹配报告
   │   ★ 停：用户确认分组字段、纳入组别、对比和配对关系
   ▼
②a geo-microarray-analysis                        芯片探针注释 + limma 差异分析
②b bulk-rnaseq-analysis                           raw counts + DESeq2 差异分析
   │   产出统一的 <prefix>_DEG.csv / <prefix>_all.csv / 交接清单
   │
   ├─► ③a enrichment-analysis（两条严格分开的路线）
   │        • 指定基因集（差异上/下调、WGCNA 颜色模块、交集列表）：仅 01 ORA（GO/KEGG）→ [04 归纳 ★停] → 03 同步出分开版棒棒糖图 + 美化图（严禁跑 GSEA）
   │        • 全转录组排序（仅限全部基因按 logFC 排序的 _all.csv）：独立 02 GSEA → NES 条形图
   │
   ├─► ③b msigdb-pathway-gene-lookup              查通路含哪些基因 / 基因在哪条通路
   │
   ├─► ④ survival-km-analysis                      每个候选基因出 KM 曲线
   │        （表达矩阵 + 临床时间/状态表）
   │
   ├─► ⑤ string-ppi-network --table=<prefix>_DEG.csv   差异蛋白互作网络
   ├─► ⑤ wgcna-analysis                            标准化/VST 矩阵的共表达网络
   ├─► ⑤ immune-infiltration                       免疫浸润反卷积 / TME 评分与基因相关性
   │
   └─► ⑥ venn-diagram                              多来源基因列表取交集（如 2 个 GSE 的 DEG）
```

**两处必须停下来的地方**（子技能里的硬规则，总控同样执行）：

1. ①→② 之间：分组是生物学判断，**必须等用户指定**分组列、取值、对比方向。
2. 富集 04→03 之间：功能归纳报告交给用户后，**必须等用户选**出图方式（A 均衡配额 / B 某功能方向）。

## 步骤间的交接文件（记住这 3 个就够）

| 交接文件 | 谁产出 | 谁消费 | 怎么接 |
|---|---|---|---|
| `<prefix>_for_enrichment.txt` | 芯片／counts 差异分析 | enrichment 全部脚本 | `--geo_dir=<产物目录>` |
| `<prefix>_DEG.csv` / `_all.csv` | 芯片／counts 差异分析 | enrichment、string、venn | 共享基因及统计列格式 |
| `<prefix>_analysis_samples.csv` | `geo-data-guide prepare` | counts 差异分析 | 表达样本 ID、已确认分组和临床字段 |

## 环境要求（详见根目录 INSTALL.md / README.md）

- `geo-data-guide` 和 MSigDB 检索只需要 Python 标准库，可独立运行。**开始 R 分析前跑 `python <套件根>/check_env.py`**：自动检测 R；**没装 R 时打印
  官方/清华镜像下载地址并询问是否自动下载（默认否，必须用户确认）**；装好后加
  `--check-packages` 可补查 R 包依赖并给出安装命令。
- **R ≥ 4.2**：geo / bulk-rnaseq / enrichment / survival / string / wgcna / immune-infiltration / venn 八个子技能；包装器
  `run_*.sh` 会自动探测 Rscript（环境变量 `RSCRIPT` > PATH > Windows 常见位置）。
- **Python ≥ 3.8（纯标准库）**：GEO 数据引导、样本信息整理和 MSigDB 查询。
- **DESeq2（Bioconductor）**：仅运行 `bulk-rnaseq-analysis` 时需要。
- MSigDB GMT 数据已内置在 `skills/msigdb-pathway-gene-lookup/data/`（约 29 MB），
  enrichment 的 MSigDB 富集也会自动找到它（同一套件的 `data/` 目录）。

## 快速上手（最小可用链）

```bash
TK=<本套件根目录>

# ⓪ 查询真实 GEO 文件；报告同时包含表达文件和临床/样本元数据
python $TK/skills/geo-data-guide/scripts/geo_data.py links GSE152418

# ① 标准化（不联网）
bash $TK/skills/geo-microarray-analysis/scripts/run_geo.sh 01_geo_normalize.R \
  --gse=GSE62452 --matrix=GSE62452_series_matrix.txt.gz --soft=GSE62452_family.soft.gz \
  --dir=./out --prefix=GSE62452
# ★ 把 ./out/GSE62452_grouping_candidates.txt 交给用户，等分组指令

# ② 差异分析（前缀带 ./out/ 以把产物统一写入 ./out/ 供下游接手）
bash $TK/skills/geo-microarray-analysis/scripts/run_geo.sh 02_deg_plots.R \
  --expr=./out/GSE62452.csv --group_file=./group.csv \
  --contrast=case-control --prefix=./out/GSE62452_T

# ③ 富集（一条命令接手）
bash $TK/skills/enrichment-analysis/scripts/run_enrich.sh 01_enrich_ora.R \
  --geo_dir=./out --gmt_sets=H --direction=all,up,down
# ★ 04 归纳跑完把报告交给用户，等选 A/B 再出美化主图

# ⑤ PPI 网络
bash $TK/skills/string-ppi-network/scripts/run_string.sh 01_string_network.R \
  --table=./out/GSE62452_T_DEG.csv --engine=api --outdir=./string_out
```

## 设计原则（所有子技能共守）

1. **不替用户做生物学决定**：分组、对比方向、出图方式都要问，脚本有硬闸门的按闸门走。
2. **决策与最终代码留痕**：每次运行输出决策文件 / 参数快照 / 可核对清单；每个分析步骤成功完成后，自动在输出目录产出带逐段中文注释的最终可复现代码文件（`*_code.R` / `*_prepare_code.py`），**仅记录最终成功版本的代码与参数，不保留中间调试或失败尝试**。若 Agent 额外执行了自定义分析步骤，也须在完成后同步输出同样规范的最终版带注释代码文件。
3. **口径一致**：上游 `change` 列拆上下调，下游不重新筛——全流程同一套阈值。
4. **图内文字一律 ASCII**：Windows 缺中文字形会把中文渲染成乱码 ASCII。
5. **回归基线**：各子技能 SKILL.md 里带实测基线数字，对不上说明中间出了错。
