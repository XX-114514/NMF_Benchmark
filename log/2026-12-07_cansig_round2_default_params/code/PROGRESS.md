# 进度记录（第二轮）

| 时间（AEDT） | 事件 |
|---|---|
| 12-07 12:10 | 用户指出 CoGAPS 只跑了 2000 次迭代（默认 50000）、cNMF 只做了 20 次分解（默认 100）。逐个核对安装版本的默认值，发现 6 个软件的参数与默认不符（见 docs/参数对照表.md） |
| 12-07 12:45 | 按用户要求：第一轮的 runs/、reports/ 和代码目录全部删除；代码重新组织为 data_prep / methods / tasks / slurm / analysis；新增 scHPF 和 Spectra；19 个变体在玩具数据上试跑全部通过 |
| 12-07 12:50 | 提交全部运行：fast 3318 个（31510895–98）、brunet/nsNMF 140 个（31510899）、CoGAPS 70 个（31510900，long 分区）、Spectra 70 个（31510901）、GeneNMF 40 个（31510902） |

| 12-07 16:40 | 快速方法 3318 个、GeneNMF 40 个全部完成，无报错 |
| 12-07 约 21:00 | Spectra 70 个全部完成；第一次分析（31519126–29）完成，无报错 |
| 12-07 22:30 | 写出 docs/结果解读.md 第一版（不含 CoGAPS；brunet、nsNMF 只有部分）。brunet 70/70、nsNMF 43/70、CoGAPS 0/70。提交第二次分析，等 brunet/nsNMF 全部结束后自动开始 |
| 12-08 | 新评分试算（5 个组合，阈值为 Claude 建议值，未最终确认）完成，结果与问题见 docs/评分试算结果.md；零分布偏高已用 d02_null_check.py 诊断。brunet 70/70、nsNMF 67/70、CoGAPS 0/70。全量重算等用户确认 |

## 待办
1. brunet/nsNMF 完成 → 第二次分析自动运行 → 更新 docs/结果解读.md 中这两个方法的数字
2. CoGAPS 完成后（预计 12-10 至 12-11）→ 再跑一次 analysis/submit_analysis.sh，补 CoGAPS 的解读
3. 推送到 GitHub（待用户确认）
