# CanSig 数据上的 NMF 探索性实验（2026-12-04 至 12-05）

[← 返回日志索引](../README_zh.md)

> **探索性实验，不是正式 benchmark。** 参数沿用 T/NK 工程预实验，没有调参；所有分数按 CanSig 自己的代码计算。
> 计划见 [CanSig 探索性实验方案](../2026-12-04_cansig_exploratory_run_zh.md)；总体设计见 [项目总计划 v2](../2026-12-03_project_plan_v2_zh.md)。
> 本实验以恶性细胞为对象，与 TME 区室（T/NK、成纤维）的工作并行。

## 先读这两份

- **[主要发现](reports/summary/FINDINGS.md)**：六条发现、计算成本、局限，以及对正式 benchmark 的启示。
- **[总报告与全部图表](reports/summary/SUMMARY.md)**：CanSig 式得分热图（单细胞、bulk）、种子分布、提取方式、共识、得分随 K 的变化、运行时间。

## 规模

- 10 个 CanSig 单细胞数据集（GBM 5、LUAD 3、cSCC 1、BRCA 1；RMS 因缺少真值签名未做），从 CanSig 原文指定的 3CA 下载，按 CanSig 代码预处理。
- 11 种 NMF 实现 + 2 个变体 + GeneNMF（CanSig 口径，0.4.0）；K = 2–12、10 个种子、多种共识方式。
- 3,038 次 NMF 运行 + 128 个跨种子共识 + 30 次 GeneNMF，约 530 CPU 小时。原始输出（约 19 GB）保存在服务器，未放入仓库。

## 目录

| 路径 | 内容 |
|---|---|
| `reports/summary/` | `FINDINGS.md`（主要发现）、`SUMMARY.md`（总报告）、全部图（PNG）和热图对应的数值表（TSV） |
| `reports/cansig_scores/` | 每个"签名集 × 数据集"的逐次运行得分：单细胞与 bulk，CanSig-code 与论文公式两种口径，含 CanSig 自己方法的锚点 |
| `reports/self_compare/<数据集>/` | 第一步自行比对报告（不看真值）：跨方法一致性热图、跨种子稳定性、随 K 的变化、患者特异性 η²、每个程序前 30 个基因 |
| `reports/seed_consistency/<数据集>/` | 10 个种子的两两配对相似度、可复现程序比例、跨种子共识的轮廓系数 |
| `reports/k_selection/<数据集>/` | 选 K 指标（种子稳定性、共识轮廓系数、相对目标值、最小程序使用度）与 CanSig 得分随 K 的曲线 |
| `code/` | 全部代码：`scripts/`（s00–s08 数据准备与分析）、`methods/`（每个方法一个脚本）、Slurm 脚本、任务表；`README.md` 为流程说明，`PROGRESS.md` 为运行过程与事故记录 |

服务器路径已替换为 `<PROJECT_ROOT>`、`<ENV_ROOT>`、`<SCRATCH>`、`<STORAGE>` 等占位符。
