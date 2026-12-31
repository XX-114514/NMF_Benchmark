# ext_pilot —— 新增外部数据集上的 NMF 运行（2026-12-08 起）

用户要求（12-08）：需要补东西或有限制的数据集先不做，先在可以直接用的数据集上做预处理并运行 NMF。
本目录与 `cansig_pilot/` 分开：方法脚本是 `cansig_pilot/methods/` 的副本，只改了路径，参数一律是各软件默认值。
**下面所有取舍和数值都是 Claude 定的，未经用户逐项确认。**

## 目录
- `data_prep/`：预处理脚本；`data/inputs/<场景>/`：各方法读的输入（4000 个 HVG 的原始计数）；`data/preprocessed/`：h5ad
- `methods/`、`tasks/`、`slurm/`：方法脚本、任务表、提交脚本；`runs/<场景>/<方法>/K<k>_s<种子>/`：结果
- `logs/prep/`、`logs/runs/`：日志

## 文献签名类（6 个场景，流程与第一批完全相同）
CanSig 的 `AnndataDir` 构建 → CanSig `preprocessing()`（默认 min_genes 1000、线粒体 ≤ 20%、只留恶性细胞、去掉 G1 细胞 ≤ 50 的样本）→ 4000 个 HVG → 只取 G1 期细胞。

| 场景 | 来源 | 计数类型 | 进入 NMF 的细胞 | 样本 |
|---|---|---|---|---|
| gojo_ependymoma | Gojo 2020 | TPM | 2906 | 20 |
| venteicher_astrocytoma | Venteicher 2017 | TPM | 4535 | 10 |
| tirosh_oligodendroglioma | Tirosh 2016 | TPM | 2475 | 6 |
| filbin_h3k27m | Filbin 2018 | TPM | 2028 | 6 |
| raghavan_pdac | Raghavan 2021 | UMI | 4342 | 21 |
| vangalen_aml | van Galen 2019 | UMI | 6345 | 17 |

未做：Jerby-Arnon 2021 滑膜肉瘤。CanSig 的构建函数在合并 Samples.csv 时报错（样本键不唯一，15 行，应是同一样本有两种测序技术）。要改构建方式才能用，属于"要补东西"，先搁置。

## 扰动类（15 个场景，`data_prep/g3_build.py`）
QC、周期打分、归一化、基因过滤调用 CanSig 的同名函数，HVG 选法相同。与文献签名类不同的地方：
1. 不筛恶性细胞，按场景规则选有明确处理标签的细胞；
2. min_genes = 200（不是 1000）；线粒体 ≤ 20% 不变；
3. 按处理条件分层抽样到最多 10000 个细胞（每层同一上限，种子 0）；
4. 用全部细胞周期的细胞，不只取 G1；
5. 只有存在与处理无关的天然分组时才设"样本"，否则是单样本，不运行 LIGER_iNMF 和 GeneNMF。
处理条件写在 `cell_meta.tsv` 的 `cond_*` 列，方法不读。

| 场景 | 来源 | 细胞 | 样本 | 条件层数（每层上限） |
|---|---|---|---|---|
| sciplex2_a549 | sci-Plex 2，4 种药 × 剂量 | 9990 | 1 | 32（334） |
| sciplex4_a549 / sciplex4_mcf7 | sci-Plex 4，两药组合 | 9995 / 9969 | 1 | 103（103 / 101） |
| adamson_upr | Adamson 2016，UPR 三支路组合敲低 | 10000 | 1 | 8（1250） |
| norman2019 | Norman 2019，单 / 双基因激活 | 9954 | 8 个上样通道 | 237（42） |
| mixseq_pool24 | MIX-Seq，24 个细胞系 × DMSO 和 3 种药 × 6 / 24 小时 | 9951 | 24 个细胞系 | （53） |
| cook_a549 / du145 / mcf7 / ovca420 | Cook 2020，TGFB1 / EGF / TNF 时间序列 | 9984 / 9997 / 7457 / 5231 | 1 | 24（471 / 470 / 不抽 / 不抽） |
| jiang_tgfb / ifng / ifnb / tnfa / ins | Jiang 2025，6 个细胞系 × 靶基因 | 9834 / 9687 / 9672 / 9744 / 9990 | 6 个细胞系 | 318 / 360 / 372 / 336 / 270（31 / 27 / 26 / 29 / 37） |

需要知道的问题：
- sci-Plex 4 的 QC 删掉约 60% 的细胞（A549 49325 → 19184），线粒体比例中位数 13–14%，这批细胞质量偏低；个别条件层只剩 5 个细胞。
- Norman、Jiang 每个条件只有 26–42 个细胞，单个扰动的信号在 1 万细胞里很弱。
- MIX-Seq、Jiang 里细胞系之间的差异会远大于处理效应。
- 计数低的 sci-Plex 上做 CanSig 式周期打分是否可靠，没有验证。

未做：sci-Plex 3、Replogle K562（压到 1 万细胞后每个条件只有十来个细胞，需要先定挑选条件的规则）。

## 运行
K = 2–12；多种子方法 3 个种子，其余种子 1；资源同第一批。任务数：fast 7359、nmfpkg 462、spectra 231、genenmf 52（合计 8104）。
CoGAPS（231 个任务，`tasks/cogaps.tsv`）没有提交：第一批的 CoGAPS 还占着 long 分区。
冒烟测试（作业 31599535，filbin_h3k27m 全部 18 个变体 + cook_ovca420 8 个变体，K = 3）通过后才全量提交。
提交方式见 `slurm/submit_runs.sh`（regular 分区每人最多排 5000 个任务，fast 分两次提交，第二次由作业 ext_submit2 自动接上）。

还没有做：任何打分或与真值的比较；真值（文献签名、处理条件）还没整理成打分脚本能读的格式。

## 后加的场景：frangieh_ifng（2026-12-09）

来源：用户 12-09 决定"IFN 的例子改用 Frangieh 2021，先确认细胞来源"。下面的取舍是 Claude 定的，未经用户逐项确认。

**细胞来源（回原文核实，Frangieh 等 2021，Nat Genet，doi:10.1038/s41588-021-00779-1）：**
- 单个患者来源的黑色素瘤细胞系 2686（MD Anderson 提供），稳定表达 Cas9，转入 744 条向导（248 个基因）的文库，感染复数 0.1。
- 三种条件：对照；IFNγ 1 ng/ml 处理 16 小时；IFNγ 预处理后与自体 TIL 共培养 48 小时（分选出活的黑色素瘤细胞）。
- 每种条件各上 8 个 10x 通道，所以条件与上样通道完全重合；文件里没有通道字段。IFNγ 条件的测序深度偏低（UMI 中位数 8743，对照 12450）。

**场景的构成（`data_prep/g3_build.py` 的 `frangieh_ifng`，单样本，10000 个细胞）：**
- 只取对照和 IFNγ 两种条件，不取共培养。
- 只用恰好检出 1 条向导的细胞。scPerturb 文件的 `perturbation` 列对多向导细胞标注不可靠（例：`STAT1_3;NO_SITE_411` 被标成 control），靶基因从 `guide_id` 解析。
- 分层：条件 ×（IFNGR1、IFNGR2、JAK1、JAK2、STAT1 各一层，其余一层）。通路敲除的细胞全取，其余每种条件 4127 个。

| 组 | 细胞 | IFN 程序预期 |
|---|---|---|
| 对照条件 | 4807（其中通路敲除 680） | 关 |
| IFNγ，通路完整 | 4127 | 开 |
| IFNγ，通路被敲除 | 1066 | 关（受了刺激但不能响应） |

列：`cond_condition`（control / IFNG）、`cond_target_gene`、`cond_guide`、`cond_class`（ctrl_guide / ifn_pathway_ko / other_ko）。
Hallmark IFNγ 响应的 200 个基因里，175 个在数据里，113 个在 4000 个高变基因里。

**运行：** 任务表单独放在 `tasks/frangieh_{fast,nmfpkg,spectra,cogaps,smoke}.tsv`（没有重新生成原来的任务表，因为还有作业在按行号读它们）。
K = 2–12、种子数、资源与其他单样本场景相同；CoGAPS 同样没有提交。
冒烟测试（作业 31625279，17 个变体，K = 3）误设成了 4 线程 24G；线程数不是方法参数，这 17 个运行保留。

**已知程序用到的基因表：** `data/priors/jiang2025_author_genelists.tsv`，由 Jiang 2025 的三个 rds 导出（172 个表）。
表名里的 `_down` 指"敲除通路调控因子后下降"，即配体诱导的基因；评价用 `<通路>_program1_down`。

## Tirosh 输入重建（2026-12-13，用户选方案 A）

- 原因：HVG 在全部周期的细胞上选，进入 NMF 的只有 G1 细胞；SPC24 只在 35 个 S/G2M 细胞里表达，在输入里整行为 0。R 的 NMF 包拒绝全零行，NMF_brunet、NMF_nsNMF、log1pNMF 三个变体共 77 个任务失败。
- 改法：`data_prep/e02_make_inputs.py` 加了可选参数 `drop_zero_genes`，去掉所选细胞里计数全为 0 的 HVG。Tirosh 新输入为 3999 个基因 × 2475 个细胞，与旧输入只差 SPC24 一行（细胞、cell_meta、非零元素数都相同）；去掉的基因记在 `input_info.json` 的 `dropped_zero_genes`。
- 旧输入移到 `data/inputs_superseded/tirosh_oligodendroglioma_4000genes_20261208/`，旧结果（GeneNMF 以外的 18 个变体）移到 `runs_superseded/tirosh_oligodendroglioma_4000genes_20261208/`。
- GeneNMF 读的是 `data/inputs_genenmf/`（全部细胞、全部基因、每个样本自选 HVG），不受影响，4 个运行保留在原处。
- 重跑：`tasks/tirosh_fast.tsv`（363）、`tirosh_nmfpkg.tsv`（22）、`tirosh_spectra.tsv`（11），共 396 个任务，作业 31672652 / 31672653 / 31672654，资源与原任务相同。
- 其他 5 个文献签名场景检查过，没有全零基因，不改。
