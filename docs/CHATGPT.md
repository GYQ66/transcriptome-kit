[简体中文](CHATGPT.md) | [English](CHATGPT.en.md)

# ChatGPT 与 Codex 使用途径

本项目包含 R/Python 脚本和本地 GMT 数据。选择入口时，先确认当前 ChatGPT/Codex 会话是否能访问项目文件、运行 Python/Bash，并在需要时运行 R。账号、客户端和运行环境的功能可能不同。

## Codex：安装可执行套件

下载或克隆本仓库，在仓库根目录运行（Windows PowerShell、macOS/Linux 终端均可）：

```bash
python install.py
```

默认安装到 `~/.agents/skills/transcriptome-kit/`。项目级安装使用 `python install.py --project <项目目录>`，自定义路径使用 `--dest <完整技能目录>`；完整说明见 [INSTALL.md](../INSTALL.md#codex-安装)。安装后在新的 Codex 对话中输入：

```text
使用 $transcriptome-kit。先检查环境，为 GSE62452 查找表达数据和临床信息，
给出下载链接及分组候选，等我确认分组后再分析。
```

如果技能没有被发现，在 Codex 中打开安装后的目录，直接要求读取根目录 `SKILL.md`。仅把 GitHub URL 粘贴到对话中，不代表文件已经下载或依赖已经安装。

## ChatGPT：添加项目说明与参考文件

对于可添加项目说明和文件的 ChatGPT 界面，可采用以下方式接入分析指导：

1. 下载本仓库，创建一个用于转录组分析的项目或对话。
2. 将下面的说明放入项目说明或首条消息，添加根目录 `SKILL.md`、`README.md`、`INSTALL.md`，按本次任务补充相应子技能的 `SKILL.md` 和参考文档。
3. 提供公开 GEO 编号或经脱敏且允许上传的数据，先获取数据来源、分组候选和分析命令，再确认分析设计。

可复制的说明：

```text
按附件 transcriptome-kit 的 SKILL.md 组织分析，先检查当前环境能否执行所需代码。
获取表达数据时同时查找临床/样本信息，核对样本 ID，展示分组候选，等我确认。
如果当前会话没有 R、Bash 或依赖包，请给出本地 Codex/终端命令；明确区分建议、
已经执行的步骤和实际生成的结果，不能把上传说明文件当作安装完成。
仅使用我允许上传和分析的数据。
```

这是项目说明接入方式。上传 Markdown 或源码 ZIP 本身不会安装 R、Bioconductor、Bash，也不保证普通聊天能执行本套件。在具有本地项目执行能力的 ChatGPT 工作环境中，可让它打开下载后的仓库并按 Codex 安装步骤执行；是否提供技能管理或 ZIP 导入入口，以当前账号界面和官方说明为准。

本项目尚未提供托管分析服务、ChatGPT App/MCP 服务或一键发布到 GPT 商店的功能。需要实际运行芯片、DESeq2 或 WGCNA 时，使用已具备相应 R 依赖的环境。

## 安装后验证

在安装目录执行：

```bash
python check_env.py --no-download
python skills/geo-data-guide/scripts/geo_data.py --help
```

R 缺失时只使用 Python 功能，或按 `INSTALL.md` 安装 R 和所需包。Windows 运行 `run_*.sh` 还需要 Git Bash；安装技能不会自动安装这些依赖。

## 参考与核验边界

- [官方 Codex Skills 文档](https://developers.openai.com/codex/skills/)
- [官方 ChatGPT Work 入门](https://learn.chatgpt.com/docs/get-started-with-work)

维护于 2026-10-21。本次环境未能访问上述官方页面，未据此确认具体账号权益、界面菜单或原生 ZIP 导入功能。安装器的文件布局及离线入口已通过本地测试，客户端自动发现仍需在目标客户端中确认。
