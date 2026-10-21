# Agent 使用说明

[简体中文](AGENT.md) | [English](AGENT.en.md)

本目录是一个 Agent Skill Suite（技能套件）。若你的客户端支持 Agent Skills
（如 Codex、WorkBuddy、Claude Code），通过安装器保留完整套件：

```bash
# WorkBuddy
python install.py --dest ~/.workbuddy/skills/transcriptome-kit

# Claude Code
python install.py --dest ~/.claude/skills/transcriptome-kit
```

Codex 默认安装：

```bash
python install.py
```

技能清单、依赖安装见 README.md 与 INSTALL.md。

按用户选择在中文和英文文档间切换；运行时传入对应 `--lang=zh|en`，不翻译用户原始数据。见 [语言说明](docs/LANGUAGE.md)。

## Agent 必读：环境检查与 R 安装询问

**运行依赖 R 的分析前，必须先运行：**

```bash
python <套件根目录>/check_env.py
```

- 检测到 R → 正常继续。
- **未检测到 R** → 脚本会打印 R 的下载地址并交互询问"是否自动下载"。
  **Agent 必须把这个询问原样转达给用户，等用户明确答复，不得代答、不得默认下载。**
  用户明确同意下载并启动安装后才可运行 `python check_env.py --yes`；`--yes` 会同意两步操作
  （或直接 `--print-download-url` 把直链给用户）；用户拒绝则把地址留给用户自行安装。
- 下载完成后 Windows 上还会**再问一次**"是否启动静默安装"，同样必须用户确认。
- 装好 R 后重跑 `python check_env.py --check-packages` 补查 R 包依赖。

`geo-data-guide` 和 `msigdb-pathway-gene-lookup` 仅需要 Python 标准库；使用这两个技能不要求安装 R。运行芯片、DESeq2、富集、生存、STRING 或韦恩图分析时，再按需检查和准备 R 环境。
