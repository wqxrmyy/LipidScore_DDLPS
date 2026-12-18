# 09_qc -- 稿件数值断言

`assert_manuscript_numbers.py` 以 `results/` 下的逐样本表为唯一依据，分三层检查
release v1.2.0 所伴随的现稿（六基因脂质代谢评分，DDLPS）：

| 层 | 检查什么 | 需要什么 |
|----|----------|----------|
| L1 | 稿件印出的每个可由逐样本表重算的数（r、R2、组均值/差、斜率、RMSE、Spearman rho、零值计数对应的比例）都从表里重算并与印刷值比对 | `results/` |
| L2 | 设计计数与表间一致性：n、分区计数、31/53 与 22/53、72 混合设计（4 患者 x 6 比例 x 3 重复）、同一列在不同表里逐位相同 | `results/` |
| L3 | 可选：`--manuscript PATH` 给一份主稿 md，确认正文确实印着这些数 | `results/` + 稿件文本（不随仓库发布） |

```
python scripts/09_qc/assert_manuscript_numbers.py --root "$LPS_DATA_ROOT"
python scripts/09_qc/assert_manuscript_numbers.py --root "$LPS_DATA_ROOT" --manuscript <main.md>
```

退出码 0 = 全部通过；1 = 有失败项（逐条打印）。仅用 Python 标准库。
模型量（偏相关、Cox 风险比、C-index 增量）不在本脚本里重拟合：偏相关由
`scripts/02_figures/fig4/fig4.R` 断言，Cox 由 `scripts/01_analysis/deconv/s513_gates_tcga.R`
打印、`fig4.R` 引用。

与 v1.1.0 的区别：v1.1.0 的断言针对 2026-11 旧稿的配对 Delta（-0.587 / P=0.078125 /
AUC 0.249），那些数现稿已不再报告，随 `scripts/07_bulk_validation/` 一起退役；
本版按现稿重写。v1.1.0 原文保留在 git 历史 tag `v1.1.0`。
