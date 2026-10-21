# transcriptome-kit

[简体中文](README.md) | [English](README.en.md) · [语言设置 / Language](docs/LANGUAGE.md)

**GEO 表达数据与临床样本获取、芯片及 bulk RNA-seq counts 分析和下游可视化技能套件**（Agent Skill Suite）。

技能覆盖：**GEO 数据和临床信息指引 → 芯片或 bulk RNA-seq counts 差异分析 → 富集分析（ORA + GSEA + 美化出图）→ MSigDB 通路检索 → KM 生存分析 → WGCNA 共表达 / 蛋白互作网络 → 韦恩图**。

每个子技能既可以在总控流程里串联使用，也可以单独拿出来用。

## 子技能一览

| # | 子技能 | 一句话 | 语言/依赖 |
|---|---|---|---|
| 1 | [geo-data-guide](skills/geo-data-guide/SKILL.md) | 查询真实 GEO 表达和临床样本文件，给直链、匹配样本并准备分组模板 | Python（纯标准库） |
| 2 | [geo-microarray-analysis](skills/geo-microarray-analysis/SKILL.md) | 芯片探针注释、标准化、limma 差异分析和多数据集合并 | R |
| 3 | [bulk-rnaseq-analysis](skills/bulk-rnaseq-analysis/SKILL.md) | 原始基因 counts + 临床分组表 → DESeq2 差异分析和 VST 表达矩阵 | R / Bioconductor |
| 4 | [enrichment-analysis](skills/enrichment-analysis/SKILL.md) | ORA + GSEA + 功能大类归纳 + 富集图 | R |
| 5 | [msigdb-pathway-gene-lookup](skills/msigdb-pathway-gene-lookup/SKILL.md) | MSigDB 十大集合通路↔基因双向检索（数据内置，离线可用） | Python（纯标准库） |
| 6 | [survival-km-analysis](skills/survival-km-analysis/SKILL.md) | Kaplan–Meier 生存分析 | R |
| 7 | [string-ppi-network](skills/string-ppi-network/SKILL.md) | STRING 蛋白互作网络 | R |
| 8 | [venn-diagram](skills/venn-diagram/SKILL.md) | 2~5 集合韦恩图与区域交集导出 | R |
| 9 | [wgcna-analysis](skills/wgcna-analysis/SKILL.md) | 共表达模块、分组与临床关联、候选 hub 和 PDF 图 | R / WGCNA |

整体流程与步骤间交接文件见 [总控 SKILL.md](SKILL.md)。

## 安装

### Codex / ChatGPT

```bash
git clone https://github.com/GYQ66/transcriptome-kit.git
cd transcriptome-kit
python install.py --lang=zh
```

安装完整套件后，在 Codex 新对话中使用 `$transcriptome-kit`。
默认使用 `~/.agents/skills/transcriptome-kit`；客户端使用其他技能目录时可指定 `--dest`。
项目级安装、旧版 Codex 路径及 ChatGPT 项目说明接入见 [INSTALL.md](INSTALL.md#codex-安装) 和 [ChatGPT 指南](docs/CHATGPT.md)。

### 方式一：装进支持 Agent Skills 的客户端（WorkBuddy / Claude Code 等）

使用安装器将完整套件放入客户端的技能目录，保留总控、共享启动库和 GMT 数据：

- WorkBuddy：`~/.workbuddy/skills/`（Windows: `C:\Users\<你>\.workbuddy\skills\`）
- Claude Code：`~/.claude/skills/`

```bash
python install.py --dest ~/.workbuddy/skills/transcriptome-kit
# Claude Code:
python install.py --dest ~/.claude/skills/transcriptome-kit
```

之后在对话里说「帮我分析 GSE62452」「做 RNA-seq counts 差异分析」「给这个 GSE 找临床分组信息」等即可触发。

### 方式二：作为命令行工具直接用

所有 R 子技能通过各自的 `run_*.sh` 包装器启动，**自动探测 Rscript 路径**并处理
Windows 中文用户名 / locale / 临时目录等环境坑：

```bash
# 依赖安装见 INSTALL.md；R 与包就绪后：
bash skills/venn-diagram/scripts/run_venn.sh \
  --set="处理组=gene_list_A.txt" --set="对照组=gene_list_B.txt" \
  --labels_confirmed=TRUE --outdir=./out

# MSigDB 检索（纯 Python，零依赖）
python skills/msigdb-pathway-gene-lookup/scripts/gmt_lookup.py find "TNF signaling"
```

## GEO 数据下载与临床分组

series matrix 有时包含表达值，有时只包含临床／样本信息；RNA-seq counts 常在补充文件中。不能假设每个 GSE 都有相同名称或用途的文件。让 GEO 指引工具检查指定 GSE 的实际目录，并分别核对表达文件、临床信息和样本 ID：

```bash
python skills/geo-data-guide/scripts/geo_data.py links GSE152418
```

工具为表达文件和临床／样本元数据输出已核验的直链，并生成各样本可用临床字段及分组候选。以这个例子为准，counts 在补充文件中，series matrix 提供疾病状态、严重程度和 GSM 对应信息。

下载后按表达矩阵样本列名整理临床表，并生成匹配报告：

```bash
python skills/geo-data-guide/scripts/geo_data.py prepare \
  --expr=counts.tsv.gz --metadata=GSE152418_series_matrix.txt.gz \
  --data-type=counts --outdir=./GSE152418
```

先检查 `<prefix>_sample_match.csv` 和 `<prefix>_grouping_candidates.txt`，再由用户确认分组字段、纳入组别和对比。文件名只能说明候选用途；打开实际内容核对格式，尤其不要把没有表达值的 series matrix 当作 counts。

## 环境要求

| 组件 | 版本 | 用于 |
|---|---|---|
| R | ≥ 4.2 | R 分析子技能 |
| DESeq2 | Bioconductor | bulk-rnaseq-analysis |
| Python | ≥ 3.8（纯标准库） | GEO 数据指引、样本整理、MSigDB 检索 |
| R 包 | CRAN + Bioconductor 若干 | 逐技能清单见 [INSTALL.md](INSTALL.md) |
| 网络 | 仅部分步骤需要 | KEGG 在线富集、STRING API；均可离线回退 |

## 第一步永远是：环境检查

安装（或克隆）后先运行环境检查脚本（纯 Python 标准库，无需任何依赖）：

```bash
python check_env.py
```

它会依次检查 **R → GMT 数据 → （可选）R 包依赖**。**如果没检测到 R，它会打印
官方与清华镜像的下载地址，并询问是否自动下载最新安装包**——不回答就默认不下载，
绝不未经确认就动你的系统：

```
[1/3] 检查 R …
  ✗ 未检测到 R（本套件 9 个技能中有 7 个依赖 R）

R 下载地址（cran）：https://cran.r-project.org/bin/windows/base/
国内镜像（清华）    ：https://mirrors.tuna.tsinghua.edu.cn/CRAN/bin/windows/base/
是否现在自动下载 R 安装包？[y/N]
```

- 回答 `y`：自动解析最新版本直链（91 MB 左右），带进度条下载到「下载」文件夹，
  下载完可再确认是否启动安装（Windows 静默安装 / macOS 打开向导）。
- 回答 `n` 或直接回车：只保留地址，你自己装。
- 装完 R 后重跑 `python check_env.py --check-packages` 还能把缺的 R 包列出来，
  并给出可直接复制的安装命令（如 `install.packages(c('svglite'))`）。
- `--mirror tuna` 强制走清华镜像；`--no-download` 只看地址不询问。

MSigDB GMT 数据（v2026.1.Hs，10 个集合 / 35,361 个基因集）**已内置**，
不需要另下数据。

## 特性

- **流水线交接**：geo 差异分析跑完生成 `_for_enrichment.txt` 交接清单，
  富集侧一条 `--geo_dir` 接手，不用手抄参数；`_DEG.csv` 可直接喂 PPI / 韦恩图。
- **决策留痕**：分组候选报告、KM 决策文件、布局坐标快照、运行参数快照——
  每一步「为什么这么做」都可回查。
- **硬闸门防越权**：分组要用户拍板、韦恩图组名要用户确认、富集出图方式要用户选，
  脚本层面强制停顿，不会悄悄替你做生物学决定。
- **跨平台包装器**：`run_*.sh` 统一处理 Windows 中文用户名、`LC_ALL` locale 陷阱、
  POSIX→Windows 路径转换、Rscript 探测；macOS / Linux 开箱即用。
- **回归基线**：各子技能附实测基线数字（如 GSE62452 上调 177 / 下调 115），
  升级或换机后可快速自检。

## 适用范围

- **适用**：bulk 转录组（GEO 芯片、TCGA 表达量）、基因列表的功能与临床解读。
- **bulk RNA-seq 支持**：原始基因 counts + 已确认的样本临床分组；TPM/FPKM 只接入适用的表达量和下游分析。
- **暂不覆盖**：FASTQ 定量、scRNA-seq，以及基于 TPM/FPKM 的 DESeq2 差异分析。

## License

MIT —— 详见 [LICENSE](LICENSE)。
