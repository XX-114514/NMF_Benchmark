# CanSig 数据上的 NMF 探索性实验（pilot）

> 2026-12-04 起。**这是探索性实验，不是正式 benchmark**：参数沿用 T/NK 工程预实验，没有调参，
> 结果只用于熟悉数据和发现问题，不用于方法排名。计划见仓库 `log/2026-12-04_cansig_exploratory_run_zh.md`。

## 目录

```
NMFbenchmark/
├── code/CanSig-benchmark/      CanSig 官方代码（main 分支，未修改；预处理和评分直接调用其中的函数）
├── data/
│   ├── zenodo/                 CanSig Zenodo 14755682：真值签名、配置、各方法结果（不含表达矩阵）
│   ├── 3ca/                    3CA 官网下载的原始数据（tar.gz 与解压目录）
│   ├── raw/                    s00 生成的 h5ad（与 CanSig ccafetcher 的构建方式相同）
│   ├── preprocessed/           s01：CanSig 预处理后的恶性细胞 + 4000 个 HVG 标记
│   └── inputs/<场景>/          s02：所有方法共用的输入（G1 期细胞 × 4000 HVG 的计数）
├── cansig_pilot/
│   ├── scripts/                s00–s05：数据准备、任务表、两步报告
│   ├── methods/                每个方法一个脚本 + 共用的小函数 + 运行器 + 说明生成
│   ├── tasks_batch1.tsv        第一批任务（432 个）
│   └── logs/
├── runs/<场景>/<方法>/K<k>_s<种子>/   每次运行：W.tsv.gz、H.tsv.gz、run_info.json、说明.md、check.json
└── reports/
    ├── self_compare/<场景>/    第一步：自行比对报告（不看真值）
    └── cansig_scores/          第二步：按 CanSig 方法的得分
```

## 流程

| 步骤 | 脚本 | 做什么 |
|---|---|---|
| s00 | `scripts/s00_build_h5ad.py` | 3CA 原始文件 → h5ad。CanSig 3ca.csv 中的旧 Dropbox 链接已失效，改用 3CA 官网当前的 tar.gz；构建时直接调用 CanSig 的 `AnndataDir` |
| s01 | `scripts/s01_preprocess_cansig.py` | 直接调用 CanSig 的 `preprocessing()`；HVG 照抄 `subsample.py`（4000 个，按样本） |
| s02 | `scripts/s02_make_inputs.py` | 统一输入：G1 期恶性细胞 × 4000 HVG 的计数；文库大小在全部基因上求和 |
| s02b | `scripts/s02b_make_toy_input.py` | 200 个细胞 × 500 个基因的玩具输入，用于几秒内试跑每个方法 |
| s03 | `scripts/s03_make_tasks.py` | 任务表：K = k、k+1、k+2；快速方法 3 个种子，慢速方法 1 个 |
| 运行 | `methods/run_one_task.sh` + `run_batch1.sbatch` | Slurm 数组，单核；环境与 T/NK 预实验相同（scrna_r_full 镜像 + nmf_py） |
| s04 | `scripts/s04_self_compare.py` | 第一步报告：跨方法一致性、跨种子稳定性、随 K 的变化、患者特异性（η²）、前 30 个基因 |
| s05 | `scripts/s05_cansig_score.py` | 第二步：CanSig 评分（直接调用其 corrs.py 与 eval.get_score），另算论文公式口径；锚点重算 CanSig 自己方法的分数 |

## 方法

| 脚本 | 方法 | 输入 | 原理轴上的位置 |
|---|---|---|---|
| `run_sklearn.py` | sklearn_fro / sklearn_kl / sklearn_fro_varnorm | CP10k（varnorm：基因缩放到单位方差） | 同一求解器，只改损失或基因加权 |
| `run_cnmf.py` | cNMF | 原始计数 | 基因加权 + 20 次分解的共识 |
| `run_nmf_brunet.R` | NMF brunet | CP10k | KL，乘法更新 |
| `run_nmf_nsnmf.R` | NMF nsNMF | CP10k | KL + 平滑矩阵诱导稀疏 |
| `run_rcppml.R` | RcppML | CP10k | Frobenius，交替非负最小二乘 |
| `run_cogaps.R` | CoGAPS | log1p(CP10k) | 贝叶斯，原子先验，MCMC |
| `run_log1pnmf.R` | log1pNMF | 原始计数 | 泊松 + log1p 链接 |
| `run_fasttopics.R` | fastTopics | 原始计数 | 泊松 NMF（主题模型） |
| `run_liger_inmf.R` | LIGER iNMF | 每个样本内归一并缩放 | 共享 W + 样本特有 V_g |

GeneNMF 不在当前镜像中，直接使用 CanSig 保存的 GeneNMF 结果。

## 数据来源（按 CanSig 原文 Data Availability）

原文（*Cancer Res* 2026；Europe PMC 全文 PMC13053056）写明：
- Zenodo 10.5281/zenodo.14755682 只提供 **"All intermediate results"**（中间结果），不含表达矩阵；
- 除 RMS 外，全部 scRNA-seq 数据从 **Curated Cancer Cell Atlas（https://www.weizmann.ac.il/sites/3CA/）** 下载；
- RMS 数据从 Figshare（https://figshare.com/projects/RMS_consensus_analysis/194417）下载；
- GitHub 仓库提供自动下载脚本（`ccafetcher.py` + `3ca.csv`）；
- TCGA bulk 数据来自 UCSC Xena。

本实验的表达数据就是从原文指定的 3CA 网站下载的。仓库自动下载脚本里的 Dropbox 链接已经失效（2026-12-04 返回 Dropbox 错误页），
所以改用 3CA 网站上同一数据集当前的下载链接（tar.gz，2025-02 更新）。

## 已知事项（截至 2026-12-04）

- **数据规模与 CanSig 原文一致**：Neftel SS2 6,696 个恶性细胞 / 26 个样本；Neftel 10X 7,442 / 7；Kim 10,409 / 12；Ji 10,529 / 8。
- **G1 期细胞**：CanSig 预处理阶段保留全部细胞，只删掉 G1 细胞 ≤ 50 的样本；整合和打分时才只用 G1 细胞（论文 Methods 的描述不够准确）。
- **打分数据**：GBM 的签名一律在 Neftel SS2 上打分，包括从 Neftel 10X 找到的签名。
- **锚点**：用同样的代码重算 CanSig 自己方法在 Kim 上的分数，与其保存值的中位差 0.011、最大差 0.053，方法之间的排序一致。差异很可能来自 3CA 数据版本（官网现在的 tar 包为 2025-02 更新）。
- **SmartSeq2 的计数是 TPM 四舍五入的伪计数**：基于计数的方法（KL/泊松、cNMF、log1pNMF、fastTopics）在 Neftel SS2 上的似然假设不成立，结果要单独看。
- 玩具测试中修正了两处问题：稀疏矩阵中显式存储的 0 会让 sklearn 的 KL 损失出错；R 中矩阵乘法会丢掉列名。

## 结果（2026-12-05 完成）

- 主要发现：`../reports/summary/FINDINGS.md`
- 总报告与全部图表：`../reports/summary/SUMMARY.md`
- 第一步自行比对报告：`../reports/self_compare/<场景>/report.md`
- CanSig 口径得分明细：`../reports/cansig_scores/<签名集>__<场景>.tsv`
- 种子一致性：`../reports/seed_consistency/<场景>/`；选 K 指标：`../reports/k_selection/<场景>/`
- 原始输出：`../runs/<场景>/<方法>/K<k>_s<种子>/`（GeneNMF：`../runs/<场景>/GeneNMF/seed<种子>/`）
