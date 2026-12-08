# CanSig 数据上的 NMF 探索性实验

> 第二轮，2026-12-07 起。第一轮（12-04 至 12-05）因参数沿用了 T/NK 预实验的设置、与软件默认值不符而作废，
> 运行结果和报告已全部删除并重跑；第一轮的代码和报告仍可在 GitHub 仓库的 `log/2026-12-05_cansig_nmf_pilot/` 查到。
> 这是探索性实验，不是正式 benchmark。

## 这个实验回答什么

在 CanSig 论文用到的 10 个恶性细胞数据集上，把各种 NMF 类方法用**各自的默认参数**跑一遍，然后：
1. 不看真值，方法之间互相比较（找到的程序是否一致、跨种子是否稳定、有多少是患者特异的）；
2. 按 CanSig 的评分方法，看各方法能否找回文献里的恶性细胞状态签名，并与 CanSig 评测过的"整合 + 聚类"方法比较。

## 运行逻辑（按顺序）

```
data_prep/  →  tasks/  →  slurm/ + methods/  →  analysis/
 准备输入       列出任务     逐个运行               出报告
```

| 步骤 | 位置 | 做什么 | 输出 |
|---|---|---|---|
| 1 数据准备 | `data_prep/s00–s02c` | 3CA 原始文件 → h5ad → CanSig 的预处理 → 所有方法共用的输入矩阵 | `../data/inputs/<场景>/` |
| 2 任务表 | `tasks/make_tasks.py` | 列出每一次运行（场景 × 方法 × K × 种子） | `tasks/*.tsv` |
| 3 运行 | `slurm/submit_runs.sh` | 按任务表提交 Slurm 数组；每个数组任务调用 `methods/run_one_task.sh` 运行一行 | `../runs/` |
| 4 分析 | `analysis/submit_analysis.sh` | s06 跨种子共识 → s05 CanSig 评分 → s04 自行比对、s07 选 K → s08 总报告 | `../reports/` |

步骤 1 的数据在第一轮已经准备好，没有变化，本轮没有重做。

## 目录

```
NMFbenchmark/
├── cansig_pilot/                 本目录：全部代码
│   ├── README.md
│   ├── docs/参数对照表.md         每个方法的默认值、第一轮用的值、本轮用的值
│   ├── data_prep/                步骤 1
│   ├── methods/                  每个方法一个脚本（run_<方法>），加共用函数和运行器
│   │   ├── common.py / common.R      读输入、CP10k、保存结果
│   │   ├── run_one_task.sh           运行任务表的一行，然后调用 describe_run.py
│   │   └── describe_run.py           检查输出并生成"说明.md"
│   ├── tasks/                    步骤 2
│   ├── slurm/                    步骤 3
│   ├── analysis/                 步骤 4；method_table.py 是方法名单
│   └── logs/
├── data/                         zenodo（CanSig 的真值和结果）、3ca（原始数据）、preprocessed、inputs、priors（Spectra 的先验）
├── runs/<场景>/<方法>/K<k>_s<种子>/   每次运行的原始输出
└── reports/                      分析结果
```

## 每次运行的输出（`runs/<场景>/<方法>/K<k>_s<种子>/`）

| 文件 | 内容 |
|---|---|
| `W.tsv.gz` | 基因 × K 的程序载荷，方法的原始输出，不做缩放 |
| `H.tsv.gz` | K × 细胞的使用度 |
| `run_info.json` | 软件版本、实际用到的参数、迭代次数、是否收敛、目标值、耗时 |
| `说明.md` | 上面信息的可读版本，加每个程序载荷最高的 10 个基因 |
| `check.json` | 自动检查的结果（形状、非负、有无 NaN、基因和细胞顺序） |
| 附件 | 各方法特有的输出，例如 cNMF 的 z-score 谱、LIGER 的 V_g、scHPF 的 gene_score、fastTopics 的迭代记录 |

GeneNMF 不输出 W、H，目录是 `runs/<场景>/GeneNMF[_default]/seed<种子>/n<元程序数>/metasigs.csv`。

## 方法

名单和一句话说明见 `analysis/method_table.py`；参数见 `docs/参数对照表.md`；每个方法在做什么写在各自脚本的开头。
共 12 个软件、21 个变体：scikit-learn（6 个变体）、cNMF、RcppML、R 包 NMF（brunet、nsNMF）、fastTopics（2）、
log1pNMF（3）、scHPF、CoGAPS、LIGER iNMF、Spectra（半监督）、GeneNMF（2）。

## K 和种子

- **核心 K**：真值签名数 k 以及 k+1、k+2（CanSig 的口径）。GBM 4–8，LUAD 3–5，SCC 3–5，BRCA 4–8。
- **扩展 K**：4 个主数据集（Neftel SS2、Neftel 10X、Kim、Ji）额外跑 K = 2–12。
- **种子**：随机初始化的快速方法在主数据集的核心 K 上 10 个种子，其余 3 个；默认初始化确定的变体和慢速方法 1 个。

## 已知事项（数据方面，第一轮核实过，仍然成立）

- 表达数据按 CanSig 原文从 3CA 网站下载。3CA 在 2025-02 更新过数据，所以用 CanSig 自己的方法重算的单细胞得分与其保存值有 0.003–0.015 的中位差；bulk 得分完全一致。
- CanSig 预处理保留全部细胞，只在整合和打分时用 G1 期细胞；GBM 的签名一律在 Neftel SS2 上打分。
- Neftel SS2 的"计数"是 TPM 四舍五入得到的，基于计数模型的方法（KL/泊松类、cNMF、scHPF 等）在这个数据集上的似然假设不成立，结果要单独看。
- RMS 数据集没有做：CanSig 的 Zenodo 里没有它的真值签名。
