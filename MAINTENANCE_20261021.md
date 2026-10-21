# 维护发布记录 / Maintenance Release Record

- 日期 / Date: 2026-10-21
- 分支 / Branch: `maintenance/english-codex-install`
- 状态 / Status: 已完成本轮维护，等待后续继续 / This maintenance pass is ready for publication; follow-up work can continue later.

## 本轮内容 / Included in this release

1. **双语环境 / Bilingual environment**
   - 保留中文文档和运行提示，同时提供英文入口及 `.en.md` 文档。
   - 文档和运行提示支持 `zh`、`en`；样本名、临床原始字段和值、基因 ID、命令参数及机器结果保持原样。
   - 可通过 `--lang=zh|en` 或 `TRANSCRIPTOME_KIT_LANG` 切换。

2. **Codex / ChatGPT 安装方式 / Installation**
   - 新增 `install.py`，支持默认用户级安装、`--project` 项目级安装和 `--dest` 自定义目录。
   - 安装器拒绝覆盖已有目录，并排除本地数据、缓存和验证输出。
   - 新增 `docs/CHATGPT.md`、`docs/LANGUAGE.md` 及对应英文页面。

3. **分析流程 / Analysis workflows**
   - 保留探针/芯片数据流程，并补充高通量测序入口说明。
   - GEO 指引支持根据 GEO 编号生成直达下载链接，并同时处理表达矩阵与临床信息。
   - WGCNA 支持按分组和临床信息分析；双组热图逻辑及边界情况已回归验证。
   - R、Python、Bash 入口统一接入本地化提示。

## 验证结果 / Validation

- 技能入口检查：10/10 通过 / 10 of 10 passed
- 安装隔离测试：5/5 通过 / 5 of 5 passed
- GEO 测试：6/6 通过 / 6 of 6 passed
- Bash wrapper 测试：2/2 通过 / 2 of 2 passed
- WGCNA 边界、双组热图和 CLI 测试通过 / WGCNA boundary, two-group heatmap, and CLI tests passed
- 批次合并验证通过 / Batch merge validation passed
- Python 语法与 R 解析检查通过 / Python syntax and R parse checks passed
- 已实测 `install.py --lang=en` 可安装完整套件 / `install.py --lang=en` successfully installed the complete kit in isolation

## 已知限制 / Known limitations

- 默认语言仍为中文；英文需显式使用 `--lang=en` 或环境变量。
- 部分历史参考文档中的长帮助文本仍需要人工润色。
- R、Python 依赖包及操作系统原生错误信息不受本地化控制。
- 本记录只覆盖本轮维护；尚未承诺新的高通量测序统一接口。

## 后续恢复 / Resume later

```bash
git switch maintenance/english-codex-install
python tests/test_install.py
python check_env.py --no-download
# 继续检查关键入口和参考文档后，再合并或发布到默认分支
```

发布前请重新确认测试数据、分析输出、缓存和本地配置均未进入 Git。/ Before a future release, recheck that test data, analysis outputs, caches, and local configuration are not tracked by Git.
