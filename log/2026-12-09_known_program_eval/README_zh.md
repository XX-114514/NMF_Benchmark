# 已知程序评价（2026-12-09 起）

[← 返回日志索引](../README_zh.md)

> 用户 12-09 提出：在某种扰动（例如 IFN）下，细胞会表现出已知的程序，评价各 NMF 算法发现这个已知程序的可能性；
> 并决定 IFN 场景用 Frangieh 2021，已知程序按"数据库、实验自己的差异基因、Jiang 作者基因表"三种来源并列报告。
> 其余做法和所有阈值都是 Claude 定的，**未经用户逐项确认**。

| 文件 | 内容 |
|---|---|
| [`01_已知程序评价结果.md`](01_已知程序评价结果.md) | 做法、Frangieh IFNγ 的结果、11 个场景（66 个已知程序、4,091 次运行）的汇总、已知问题和下一步 |
| [`02_数学逻辑.md`](02_数学逻辑.md) | 全项目的数学定义：各方法的目标函数、签名提取、score_genes、三种相关、CanSig 得分、新评分 v1.3、g01 / g02 / g04 的读数 |
| `code/g04_known_program.py` | 每个场景：构造已知程序、真值筛查、随机程序阈值、逐次运行的检出读数和 CanSig 得分。依赖 `../2026-12-09_perturbation_scoring/code/g02_perturb_detect.py` 和 `../2026-12-08_cansig_scoring_analysis/code/s05_cansig_score.py` |
| `code/g05_known_program_report.py` | 汇总：按来源、按 K、来源之间的一致性、与其他评分的比较 |
| `code/run_g04.sbatch` | Slurm 数组提交脚本（这次实际是在交互作业里逐个场景运行的） |
| `known_program/<场景>/` | g04 输出：`truths`、`truth_genes`、`truth_truth_corr`、`null_tau`、`detect_long`、`score_long`（大表为 `.tsv.gz`） |
| `known_program/_summary/` | g05 输出，`summary.md` 是汇总表的文字版 |

输入数据（细胞、高变基因、处理条件、先验基因集）见 [`../2026-12-08_ext_pilot_runs/`](../2026-12-08_ext_pilot_runs/README_zh.md)。
没有上传的是各方法的 W、H 和预处理后的表达矩阵（体积原因），重建方法也写在那里。

NMF brunet、nsNMF 在部分场景上还没跑完，暂不进汇总；CoGAPS 没有在这些场景上运行。
代码中的服务器路径已换成占位符 `<NMFBENCH_ROOT>`、`<PANCANCER_ROOT>`。
代码按服务器上的目录结构导入（`cansig_pilot/perturb/` 下的 g02、g04，`cansig_pilot/analysis/` 下的 s05），在本仓库中运行时需把这几个文件放回同样的相对位置。
