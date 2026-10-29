# 维护记录 / Maintenance Record

- 日期 / Date: 2026-10-29
- 分支 / Branch: `maintenance/english-codex-install`

## 本轮维护

- 修复 Python 测试发现入口：新增测试包标记后，`python -m unittest discover -v` 会实际执行根目录的 7 个测试，不再出现“0 个测试但成功”。
- 将 GEO 指引的 6 个 Python 测试加入独立验证命令：
  `python -m unittest discover -s skills/geo-data-guide/tests -v`。
- 新增 `.github/workflows/python-validation.yml`，在推送到 `main` 或维护分支、以及提交到 `main` 的 PR 时运行 Python 测试和语法编译检查。
- CI 只验证 Python 标准库入口，不假设 GitHub runner 已安装 R、Bioconductor 或分析数据。

## 验证

- 根目录 Python 测试：7/7 通过。
- GEO 指引测试：6/6 通过。
- Python 编译检查：通过。
- `git diff --check`：通过。
- R/WGCNA 测试：当前环境仍未安装 `Rscript`，未执行。

## 后续

- 在具备 R 4.2+、Bioconductor 和所需包的环境中重跑 R、WGCNA、批次合并回归测试。
- 继续人工润色 `skills/locales/messages.tsv` 中尚未校对的长英文提示。
- 若要把 RNA-seq 原始 reads（FASTQ）纳入套件，需要另行设计定量与临床样本映射接口；当前接口从已整理的 gene counts 开始。
