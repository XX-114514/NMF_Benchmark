# 外部数据集上的 NMF 运行（ext_pilot，2026-12-08 起）

[← 返回日志索引](../README_zh.md)

> 用户 12-08 要求：先在可以直接用的外部数据集上做预处理并运行 NMF；12-09 加入 Frangieh 2021（IFNγ）。
> 方法脚本是 CanSig 数据第二轮的副本，只改了路径；**参数一律为各软件默认值**。
> 数据集的取舍、细胞筛选、抽样上限等都是 Claude 定的，未经用户逐项确认。
> 原始数据的下载与核查见另一分支上的 `2026-12-08_external_truth_data/`（110 个文件，34.7 GB）。

服务器上的原始说明见 [`02_ext_pilot_README_原文.md`](02_ext_pilot_README_原文.md)（含每个场景的细胞来源、条件分层、Frangieh 的细胞系和标签问题）。

## 目录

| 路径 | 内容 |
|---|---|
| `code/data_prep/` | 预处理：`e00`–`e02`（文献签名类，调用 CanSig 的预处理函数）、`g3_build.py`（15 + 1 个扰动场景的构建规则）、`g3_jiang_export.R`（从 Jiang 2025 的 Seurat 对象导出）、`e02c_export_for_genenmf.py`、各 `.sbatch` |
| `code/methods/` | 各方法的运行脚本（`run_sklearn.py`、`run_cnmf.py`、`run_rcppml.R`、`run_nmf_brunet.R`、`run_nmf_nsnmf.R`、`run_fasttopics.R`、`run_log1pnmf.R`、`run_schpf.py`、`run_liger_inmf.R`、`run_genenmf.R`、`run_spectra.py`、`run_cogaps.R`）和统一入口 `run_one_task.sh`；每个脚本开头写明了模型和参数 |
| `code/slurm/`、`code/tasks/make_tasks.py` | 提交脚本和任务表生成 |
| `tasks/*.tsv` | 实际提交的任务表（场景 × 方法 × K × 种子） |
| `data/priors/` | MSigDB Hallmark（2025.1，Spectra 的先验和已知程序 db 来源）；Jiang 2025 作者通路基因表（172 个表，`file/list/rank/gene` 四列） |
| `data/inputs_meta/<场景>/` | 每个场景进入 NMF 的细胞（`cells.txt.gz`）、4000 个高变基因（`genes.txt`）、细胞注释和处理条件（`cell_meta.tsv.gz`，`cond_*` 列，方法不读）、输入说明（`input_info.json`） |

方法的模型和目标函数集中写在 [`../2026-12-09_known_program_eval/02_数学逻辑.md`](../2026-12-09_known_program_eval/02_数学逻辑.md) 第 1 节。

## 场景和运行数（截至 2026-12-10）

文献签名类 6 个：gojo_ependymoma、venteicher_astrocytoma、tirosh_oligodendroglioma、filbin_h3k27m、raghavan_pdac、vangalen_aml。
扰动类 16 个：sciplex2_a549、sciplex4_a549、sciplex4_mcf7、adamson_upr、norman2019、cook_{a549, du145, mcf7, ovca420}、mixseq_pool24、jiang_{ifng, ifnb, tnfa, tgfb, ins}、frangieh_ifng。

K = 2–12；多种子方法 3 个种子。完成的运行 8,028 次（按 `run_info.json` 计，每个场景 298–400 次）。CoGAPS 在这些场景上没有提交。

## 没有上传的部分及如何重建

| 内容 | 服务器上的大小 | 重建方法 |
|---|---|---|
| 原始数据（h5ad、Seurat 对象等） | 3.1 GB（本目录用到的）；全部外部数据 34.7 GB | 按 `2026-12-08_external_truth_data/` 的下载清单获取 |
| 预处理后的 h5ad（全部基因，对数归一化） | 8.5 GB | `code/data_prep/` 中的 `e01_preprocess_g4.py`（文献签名类）、`g3_build.py`（扰动类） |
| 方法输入（4000 HVG 原始计数，`.mtx`） | 1.2 GB；GeneNMF 用的按样本拆分版本 10 GB | `e02_make_inputs.py`、`e02c_export_for_genenmf.py`；细胞和基因必须与 `data/inputs_meta/` 中的一致 |
| 运行结果（每次运行的 W、H、`run_info.json`） | 8,028 个目录 | 用 `tasks/*.tsv` 和 `code/methods/run_one_task.sh` 重跑；随机种子已写在任务表里 |

代码中的服务器路径已换成占位符：`<NMFBENCH_ROOT>`（项目根目录）、`<PANCANCER_ROOT>`（软件环境和镜像所在目录）、`<STORAGE_ROOT>`（容器挂载的存储根目录）。
运行环境：apptainer 镜像 `scrna_r_full.sif`（R 4.3.3 + nmf_py Python 环境），见 [`../2026-12-07_cansig_round2_default_params/`](../2026-12-07_cansig_round2_default_params/README_zh.md)。
