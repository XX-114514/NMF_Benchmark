# CanSig 数据上的 NMF 实验 · 第二轮：改用各软件的默认参数（2026-12-07 起）

[← 返回日志索引](../README_zh.md)

> **状态（12-08）：未完成。** CoGAPS 的 70 个运行仍在计算（预计 12-10 至 12-11 结束），NMF_nsNMF 完成 67/70。
> 本目录的报告是 12-07 晚第一次分析的结果（不含 CoGAPS；brunet、nsNMF 只有当时已完成的部分），CoGAPS 完成后会整体更新。

## 为什么重做

第一轮（[`../2026-12-05_cansig_nmf_pilot/`](../2026-12-05_cansig_nmf_pilot/README_zh.md)）沿用了 T/NK 工程预实验的参数。
用户 12-07 指出 CoGAPS 只跑了 2000 次迭代（软件默认 50000）、cNMF 只做了 20 次分解（默认 100），要求全部推倒重来，并且不再依赖 T/NK 预实验的设置。
逐个核对安装版本的默认值后，12 个软件中有 6 个与默认值不符（CoGAPS、cNMF、scikit-learn、RcppML、fastTopics、log1pNMF）。**第一轮结果作废。**

第二轮的规则：参数从安装的软件版本里读默认值；迭代上限只提高、不降低；每个软件保留一个"纯默认"变体；另设随机初始化的变体用于多种子分析。
逐项对照见 [`code/docs/参数对照表.md`](code/docs/参数对照表.md)。同时新接入 scHPF 和 Spectra（用户 12-07 要求）。

## 先读

- [`code/docs/结果解读.md`](code/docs/结果解读.md)：对代码和结果的解读（第一版）。
- [`reports/summary/SUMMARY.md`](reports/summary/SUMMARY.md)：CanSig 口径得分的总报告和全部图表。
- [`code/README.md`](code/README.md)：运行逻辑（数据准备 → 任务表 → Slurm + 各方法脚本 → 分析）。
- 适配 NMF 的新评分及其结果在 [`../2026-12-08_cansig_scoring_analysis/`](../2026-12-08_cansig_scoring_analysis/README_zh.md)。

## 规模（截至 12-08）

| 组 | 运行数 | 状态 |
|---|---|---|
| 快速方法（scikit-learn 6 个变体、cNMF、RcppML、fastTopics 2 个、log1pNMF 3 个、scHPF、LIGER） | 3318 | 全部完成 |
| GeneNMF（CanSig 参数、0.4.0 默认参数） | 40 | 全部完成 |
| Spectra（半监督，Hallmark 先验） | 70 | 全部完成 |
| NMF_brunet / NMF_nsNMF | 70 / 70 | 70 完成 / 67 完成 |
| CoGAPS（50000 次迭代） | 70 | 0 完成，运行中 |

## 目录

| 路径 | 内容 |
|---|---|
| `code/` | 全部代码：`data_prep/`、`methods/`（每个方法一个脚本）、`tasks/`、`slurm/`、`analysis/`（s04–s10 与 `scoring/`）、`docs/`、`README.md`、`PROGRESS.md` |
| `reports/cansig_scores/` | CanSig 口径的逐次运行得分（单细胞、bulk），含 CanSig 自己方法的锚点 |
| `reports/self_compare/`、`seed_consistency/`、`k_selection/` | 自行比对、种子一致性与跨种子共识、选 K 指标 |
| `reports/summary/` | 总报告、图和数值表 |

原始输出（W、H 等）保存在服务器，未放入仓库。服务器路径已换成占位符 `<NMFBENCH_ROOT>`、`<PANCANCER_ROOT>`，所以仓库里的脚本需要把占位符换回实际路径才能运行。
