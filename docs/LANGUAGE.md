# 语言设置

[简体中文](LANGUAGE.md) | [English](LANGUAGE.en.md)

中文和英文同时提供，原中文文档保留。页面顶部链接切换同一份指南的语言。
根目录和各子技能的 `SKILL.md` 是发现入口；需要英文说明时读取同目录 `SKILL.en.md`，参考文档使用 `.en.md` 后缀。
直接告诉 Agent「切换为英文」或「切换为中文」，即可切换对话及后续命令的提示语言。

## 命令行

默认中文。环境变量用于后续命令；`--lang` 优先于环境变量，只作用于该次调用。支持 `zh`、`en`，其他值报错。

```bash
export TRANSCRIPTOME_KIT_LANG=en
python check_env.py --no-download
python skills/geo-data-guide/scripts/geo_data.py --lang=zh --help
bash skills/wgcna-analysis/scripts/run_wgcna.sh 01_wgcna.R --lang=en --help=TRUE
```

Windows PowerShell：

```powershell
$env:TRANSCRIPTOME_KIT_LANG = 'en'
python check_env.py --no-download
$env:TRANSCRIPTOME_KIT_LANG = 'zh'
```

Python 入口支持 `--lang=en` 和 `--lang en`，也可放在子命令之后；R 和 Bash 包装器使用 `--lang=en` 等号形式。
Python 安装器、环境检查、GEO 指引、MSigDB 查询和 R 分析脚本共用内置提示词表，不需要在线翻译或额外翻译依赖。

## 数据与结果

语言设置影响本套件内置的帮助、进度、错误说明和已标记的报告说明。样本名、临床原始字段和值、基因 ID、GEO 标题、文件路径、CSV/JSON 字段及统计结果保持原样。
已有结果文件不会因切换语言自动重写；在新的输出目录运行命令获得相应语言报告。
图内标题和坐标文字继续使用英文 ASCII；R/Python 本身、依赖包和系统的原生错误由各自环境决定。

英文页面使用同一套命令和算法。历史验证数字描述原测试条件；语言切换不表示重新运行了全部公开队列。
