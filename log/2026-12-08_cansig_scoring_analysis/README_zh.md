# CanSig 评分方法分析与适配 NMF 的评分（2026-12-08）

[← 返回日志索引](../README_zh.md)

> **关于设定的来源：** 新评分的全部阈值最初都是 Claude 的建议值。用户 12-08 先同意按建议值试算；试算暴露 3 个问题后，
> 用户决定"同时报告两种基线；筛查和冗余按 Claude 推荐的做"。具体数值仍是 Claude 选定的。逐项来源见 `04_评分试算发现的问题.md` 第 0、5 节。

| 文件 | 内容 |
|---|---|
| `01_CanSig评分方法分析.md` | CanSig 评分的 6 个步骤、它与 NMF 不相配的 4 个环节、实测数字、建议的衡量方式 |
| `02_NMF适配评分计划.md` | 新评分的计划。第 10 节：v1.1 的建议值、理由和可能的问题；第 11 节：试算要点；第 12 节：v1.2 的修改 |
| `03_评分试算结果.md` | v1.1 在 5 个组合上的试算结果 |
| `04_评分试算发现的问题.md` | 试算发现的 3 个问题：现象、证据、原因、处理、仍未解决的部分，以及每项决定的来源 |
| `05_新评分全量结果解读.md` | v1.2 对全部运行重算后的解读（16 个组合，不含 CoGAPS） |
| `diagnostics/` | 12-08 最初的诊断（d01）：5 个组合各 4 张表 |
| `trial/` | v1.1 试算的原始输出，含零分布诊断 `null_check_*.tsv` |
| `nmf_scores/` | v1.2 全量重算的输出（16 个"签名集 × 发现数据集"），`summary/SUMMARY.md` 为汇总；逐运行的大表为 `.tsv.gz` |
| `code/` | `nmf_scoring.py`（公式）、`test_nmf_scoring.py`（单元测试）、`s09_nmf_score.py`（评分）、`s10_nmf_score_report.py`（汇总）、`t01_trial.py`（v1.1 试算，已归档）、`d01`、`d02`（诊断）、`s05_cansig_score.py`（CanSig 口径） |

说明：
- 评分基于第二轮运行（各软件默认参数，见 [`../2026-12-07_cansig_round2_default_params/`](../2026-12-07_cansig_round2_default_params/README_zh.md)）。CoGAPS 尚未完成，不在结果里。
- 第一轮（`../2026-12-05_cansig_nmf_pilot/`）因参数与软件默认值不符已作废。
- 代码中的服务器路径已换成占位符 `<NMFBENCH_ROOT>`、`<PANCANCER_ROOT>`。
