# 扰动数据（G3）上的评分（2026-12-09 起）

[← 返回日志索引](../README_zh.md)

> 用户 12-08 决定阶段二先做扰动数据，12-09 要求先推进。评分设计和数值都是 Claude 定的，未经用户逐项确认。
> 数据预处理和 NMF 运行来自另一项工作（服务器上的 `ext_pilot/`，各软件默认参数）；这里只有评分。

| 文件 | 内容 |
|---|---|
| `01_扰动数据评分计划.md` | 为什么做、评分设计（真值 = 实验设计；主视图 = 方法自己的使用度）、试算范围 |
| `02_扰动数据试算结果.md` | 第一次试算（6 个场景，Adamson 见第 7 节）：方法排序与 CanSig 数据上的基本无关 |
| `code/g01_perturb_score.py`、`run_g01.sbatch` | 评分脚本（依赖 `../2026-12-08_cansig_scoring_analysis/code/nmf_scoring.py`） |
| `03_扰动数据直接检测结果.md` | 直接检测（g02）：留出检测 r_cv、线性读出、不依赖 NMF 的上限；以及 CanSig 排序能否预测扰动上的表现（g03） |
| `code/g02_perturb_detect.py`、`run_g02.sbatch`、`run_g02_multi.sbatch` | 直接检测脚本（单样本 / 多样本场景） |
| `code/g03_cansig_vs_perturb.py` | CanSig 得分与扰动检测的比较 |
| `code/g06_sensitivity.py` | 12-11 补：g03 结论的敏感性检查（去掉个别方法、只在同一批真值上比较），输出 A10、A11；据此撤回了“CanSig 排序在基因层面有意义” |
| `perturb_detect/<场景>/`、`perturb_detect/summary/` | g02 / g03 / g06 输出（大表为 `.tsv.gz`）；`jiang_ins` 没有可检测的真值，只有靶点筛查表 |
| `perturb_scores/<场景>/` | 输出：`truths`、`null`、`scores_long`、`per_truth`、`per_program`、`withdrawal`（大表为 `.tsv.gz`） |

代码中的服务器路径已换成占位符 `<NMFBENCH_ROOT>`、`<PANCANCER_ROOT>`。

数学定义见 [`../2026-12-09_known_program_eval/02_数学逻辑.md`](../2026-12-09_known_program_eval/02_数学逻辑.md) 第 7、8 节；输入数据见 [`../2026-12-08_ext_pilot_runs/`](../2026-12-08_ext_pilot_runs/README_zh.md)。
