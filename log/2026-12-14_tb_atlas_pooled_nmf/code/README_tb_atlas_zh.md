# 全量泛癌 T/NK 与 B/浆细胞图谱上的 NMF 合并分解（tb_atlas）

> 2026-12-08 起。探索性运行，不是正式 benchmark。**这次不打分**（用户 12-08：先不用打分，只看各 NMF 在泛癌 T/B 图谱上的运行情况）。
> 做法借鉴 CanSig 数据第二轮（`../cansig_pilot/`）：合并分解、所有方法共用同一份输入、参数用各软件默认值、同样的任务表和输出格式。
> 每一步的时间、作业号、遇到的问题和处理都记在 [`PROGRESS.md`](PROGRESS.md)；设计、参数、与 CanSig 版的全部差别记在 [`docs/设计与参数.md`](docs/设计与参数.md)。

## 这次运行回答什么

把 CanSig 第二轮的"快速方法"（8 个软件、15 个变体）原样搬到全量图谱上（T/NK 71 万细胞、B/浆细胞 22 万细胞，各 37 个来源），看：
1. 哪些方法能跑完、是否收敛、要多少时间和内存；
2. 合并分解出来的程序长什么样：载荷最高的基因是什么，使用度集中在哪些来源、哪种细胞大类。

## 用户的决定（2026-12-08）

| 事项 | 决定 |
|---|---|
| 细胞范围 | 全量，包含 12-03 划出的 13 个留出来源。**后果：T/B 线的留出集已被看过，以后不能再当独立验证。** |
| 缩减轨道（Spectra、NMF_brunet、NMF_nsNMF、CoGAPS） | 暂时不跑 |
| 其余设置 | 按 Claude 的默认或推荐值（逐项见 `docs/设计与参数.md`，都标了来源） |
| 评分 | 不做 |
| 记录 | 全部详细记录 |

## 运行逻辑

```
data_prep/  →  tasks/  →  slurm/ + methods/  →  analysis/
 准备输入       列出任务     逐个运行               汇总运行情况
```

| 步骤 | 位置 | 做什么 | 输出 |
|---|---|---|---|
| 1 数据准备 | `data_prep/s01_build_inputs.py` | 从 analysis-ready v1 取出全部 T/NK、B/浆细胞，选 4000 个 HVG，写成所有方法共用的输入 | `data/inputs/<场景>/` |
| 2 任务表 | `tasks/make_tasks.py` | 列出每一次运行（场景 × 方法 × K × 种子） | `tasks/*.tsv` |
| 3 运行 | `slurm/submit_runs.sh <任务表>` | 提交 Slurm 数组；每个数组任务调用 `methods/run_one_task.sh` 运行一行 | `runs/` |
| 4 汇总 | `analysis/s01_run_status.py` | 完成/未收敛/失败计数、耗时、内存、每个程序的基因和使用度分布 | `reports/` |

## 目录

| 路径 | 内容 | 权限 |
|---|---|---|
| `README.md`、`PROGRESS.md`、`docs/` | 说明、进度记录、设计与参数 | 组内可读 |
| `data_prep/`、`methods/`、`tasks/`、`slurm/`、`analysis/` | 全部代码 | 组内可读 |
| `logs/` | Slurm 日志、`submitted_jobs.txt`（每次提交的作业号和参数） | 组内可读 |
| `reports/` | 汇总结果（不含细胞级数据） | 组内可读 |
| `data/inputs/<场景>/` | 输入矩阵和细胞元数据（含样本键、细胞名） | 仅本人（700） |
| `runs/<场景>/<方法>/K<k>_s<种子>/` | 每次运行的原始输出（H 含细胞名） | 仅本人（700） |

## 每次运行的输出

| 文件 | 内容 |
|---|---|
| `W.tsv.gz` | 基因 × K 的程序载荷，方法的原始输出，不做缩放 |
| `H_cells_x_K.tsv.gz` | 细胞 × K 的使用度（每行一个细胞；CanSig 版是 K × 细胞的宽表，这里细胞太多改成长表） |
| `run_info.json` | 软件版本、实际参数、迭代次数、是否收敛、目标值、拟合耗时、峰值内存、节点、作业号 |
| `wall_seconds_total.txt` | 含读数据和写结果的总耗时（秒） |
| `说明.md` | 上面信息的可读版本；每个程序载荷最高的 10 个基因；每个程序使用度最多的来源及占比、各 V7 大类占比 |
| `usage_share_by_source.tsv` | 每个程序的使用度在 37 个来源上的分布 |
| `check.json` | 自动检查（形状、非负、有无 NaN、基因和细胞顺序）；有它才算这次运行完成 |
| 附件 | cNMF 的 z-score 谱和 density 0.1 的 W、LIGER 的 V_g、scHPF 的 gene_score / cell_score、fastTopics 的迭代记录、varnorm 的 gene_sd |

## 真值与解读（12-13 探索稿）

见 `docs/真值与结果解读方案.md`；试算代码 `analysis/s02_reference_sets.py`、`s03_explore_programs.py`、`s04_paired_lineage.py`，结果 `reports/explore_truth/`。g30 场景（30 个来源，含 IG/TCR 恒定区）见 PROGRESS.md 12-13。

## 12-14：基因空间、外部真值、dev 场景

- `docs/基因空间问题分析.md`：为什么当前输入漏掉增殖、NK、Type 17、生发中心标记，而 CanSig 线没有（主要原因是 HVG 规则）；可选做法待用户决定。代码 `data_prep/s03_hvg_rules.py`，结果 `reports/gene_space/`。
- `docs/外部真值数据说明.md`：不做植入后，用作真值的外部数据逐项说明。
- dev 场景：只用 24 个开发来源（`python -I data_prep/s01_build_inputs.py <TNK|BPlasma> dev`，`tasks/make_tasks.py dev`，`slurm/submit_dev.sh`），跑完后投影到留出来源。
