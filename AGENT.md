# Agent 使用说明

本目录是一个 Agent Skill Suite（技能套件）。若你的客户端支持 Agent Skills
（如 WorkBuddy、Claude Code），把 `skills/` 下的各子目录复制到技能目录即可：

```bash
# WorkBuddy
cp -r skills/* ~/.workbuddy/skills/

# Claude Code
cp -r skills/* ~/.claude/skills/
```

复制后建议同时把根目录的 `SKILL.md` 也放进技能目录（可选，用于总控编排提示）：

```bash
mkdir -p ~/.workbuddy/skills/transcriptome-kit
cp SKILL.md ~/.workbuddy/skills/transcriptome-kit/
```

技能清单、依赖安装见 README.md 与 INSTALL.md。

## Agent 必读：环境检查与 R 安装询问

**运行依赖 R 的分析前，必须先运行：**

```bash
python <套件根目录>/check_env.py
```

- 检测到 R → 正常继续。
- **未检测到 R** → 脚本会打印 R 的下载地址并交互询问"是否自动下载"。
  **Agent 必须把这个询问原样转达给用户，等用户明确答复，不得代答、不得默认下载。**
  用户同意下载后可交互运行 `python check_env.py`（或先用 `--print-download-url` 把直链给用户）；仅在用户明确同时授权“自动下载并静默安装”时才可传 `--yes`；用户拒绝则把地址留给用户自行安装。
- 下载完成后 Windows 上还会**再问一次**"是否启动静默安装"，同样必须用户确认。
- 装好 R 后重跑 `python check_env.py --check-packages` 补查 R 包依赖。

`geo-data-guide` 和 `msigdb-pathway-gene-lookup` 仅需要 Python 标准库；使用这两个技能不要求安装 R。运行芯片、DESeq2、富集、生存、STRING、WGCNA、免疫浸润或韦恩图分析时，再按需检查和准备 R 环境。

## 每步骤产出最终版带注释代码文件

- 套件内所有可运行分析步骤成功结束后，均会自动在输出目录生成一份结构化、带中文注释的独立代码文件（如 `<prefix>_01_ora_code.R`、`<prefix>_01_wgcna_code.R`、`<prefix>_prepare_code.py` 等）。
- 该文件通过原子覆盖写入，**仅保留本步骤最终成功运行的版本与参数，不记录中间排错或试运行过程**。
- 若分析过程中需要补充自定义脚本或临时分析步骤，Agent 也应在最终确认成功后整理并输出一份同样规范、仅含最终版本的带注释代码文件。
