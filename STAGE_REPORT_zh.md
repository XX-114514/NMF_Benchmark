# NMF Benchmark 阶段性报告：2026-11-22 至 2026-12-14

[English（完整版，含图）](STAGE_REPORT.md) · [图表说明](STAGE_REPORT_FIGURES_zh.md) · [← 主页](README_zh.md) · [项目日志](log/README_zh.md)

> 阶段性报告 · 截至 2026-12-14 · Xin Xiong
>
> **当前阶段**：真实数据探索阶段。已在 CanSig 的恶性细胞数据（10 个数据集）、22 个外部数据集（文献签名类 + 扰动类）和泛癌 T/NK、B/浆细胞图谱上，按各软件默认参数跑完或正在跑 21 个 NMF 方法变体，并设计、试用了三套评分。**总计划 v2 中的模拟层（生成器 C、原理消融）还没有开始**，所以下文的结论都来自真实数据上的探索性比较，不是正式 benchmark 结论。
>
> **关于数字的来历**：所有评分的阈值和数量（每个程序取 50 个基因、零分布 95% 分位数、信度下限 0.5、sep ≥ 0.30、超几何 p < 0.01 等）都是 Claude 定的，**未经逐项确认**。用户确定过的决定在第 7 节逐条列出。
>
> **本报告引用了两个尚未合并的分支**：`claude/stage-summary-20261213`（CoGAPS 补齐后的全量重算）和 `claude/tb-atlas-truth-gene-space`（T/B 图谱）。对应链接直接指向分支；合并后目录名不变。

---

## 1. 一页摘要

**做了什么**

| 工作线 | 数据 | 运行规模 | 状态 |
|---|---|---|---|
| A. CanSig 数据（恶性细胞） | 10 个数据集（CanSig 原文数据） | 21 个变体，3,638 个任务 | **全部完成**（CoGAPS 12-13 补齐） |
| B. 外部数据集（ext_pilot） | 6 个文献签名类 + 16 个扰动类 | 8,415 个任务 | **全部完成**（Tirosh 12-13 修输入后重跑 396 个，12-14 完成）；CoGAPS 未在此运行 |
| C. 扰动数据评分 | B 中的 6–11 个扰动场景 | g01 / g02–g03 / g04–g05 三套评分，4,331 次运行进入已知程序评价 | **全部完成**（12-12 补入 K = 2 后重算） |
| D. 泛癌 T/NK、B/浆细胞图谱合并分解 | T/NK 711,683 个细胞、B/浆 220,115 个细胞，37 个来源 | 4 个场景 × 322 = 1,288 个任务 | 主场景 316/322；g30、dev、g30s 运行或排队中；**不打分** |

**目前能说的结论（都附带第 6 节的问题）**

1. **在 CanSig 数据上，方法排序在两种评分下基本一致**：新评分（患者内相关、扣除表达量匹配的零分布）与 CanSig 原评分的方法排序秩相关 0.93。CanSig 自己的整合 + 聚类方法（BBKNN、scalop、scVI）仍排在所有 NMF 之前；NMF 中 GeneNMF 最高。
2. **数据集之间的差别大于方法之间的差别**，得分还随 K 升高；迭代上限和跨种子共识的影响都小。
3. **CoGAPS 跑满默认 50,000 次迭代后在 21 个变体中排第 17**，偏低不是"没跑够"造成的。
4. **在扰动数据上，CanSig 数据上的排名几乎预测不了谁更能找到真实扰动程序**：留出检测的方差里真值占 81%、K 占 4%、方法只占 0.4%（12-12 重算后的数；`扰动数据直接检测结果.md` 仍写 82% / 3.6% / 0.3%）；NMF 整体也没有比 PCA 更会找扰动。
5. **在所有评分里方向一致的只有两点**：不加权的 Frobenius（sklearn_fro、RcppML）在小 K 时差；逐样本分解再合并（GeneNMF）在多细胞系数据上好。
6. **取基因的方式会改变名次**：输入做过基因缩放或在对数尺度建模的方法用原始载荷取基因更好，CP10k + Frobenius / KL 的方法用特异性取基因更好。只用一种取法比较会偏向与之相配的方法。
7. **T/B 图谱上输入的基因空间是主要瓶颈**：当前 HVG 规则实际等于检出率过滤，漏掉增殖、NK、Type 17、生发中心标记；换成 CanSig 的规则后标记进入，但污染基因也大量进入（g30s 场景正在检验）。

---

## 2. 研究问题的定位（与主页相比的变化）

主页（12-04）写的是"NMF 引擎 × 整合策略"的二因素设计。12-03 的[项目总计划 v2](log/2026-12-03_project_plan_v2_zh.md)把定位改为：

> **NMF 类方法的数学假设（损失、基因加权、正则、链接函数、共识、多样本结构、K），在什么样的生物学结构和数据条件下，会系统性地改变基因表达程序的可识别性、失败方式、可复现性和下游临床结论？**

也就是一个显式考虑模型假设的评测框架，而不是软件排名。总计划 v2 用分级真值组织证据：

| 级别 | 内容 | 本阶段情况 |
|---|---|---|
| G1 纯模拟 | 生成器 C（拷贝数、六类程序、模型匹配 / 错配） | **未开始**（只有 11 月的生成器 A 原型和 E3 负对照） |
| G2 半合成植入 | 真实背景 + 植入程序 | 恶性细胞线未做；T/B 图谱线**用户 12-14 决定不做植入** |
| G3 扰动 / 自然实验 | sci-Plex、Cook EMT、Adamson、MIX-Seq、Jiang 2025、Frangieh 2021 等 | **已运行、已评分**（第 4 节） |
| G4 文献参照 | CanSig 数据集及其状态签名；3CA 其他数据集 | CanSig 10 个数据集已评分；6 个外部文献签名场景**已运行、未评分** |
| G5 无真值一致性 | 跨种子、跨 K、跨数据集 | 种子一致性和共识已做；T/B 图谱的 dev → 留出检验在排队 |

实际推进顺序与计划 v2 的 P0–P9 不同：先在真实数据（G3、G4）上把全部方法以默认参数跑通，再回头修评分。这是因为 12-04 起用户要求"先按 CanSig 的恶性细胞数据推进"，之后又陆续加入扰动数据和 T/B 图谱。

```mermaid
flowchart LR
    P[总计划 v2<br/>12-03] --> R1[CanSig 第一轮<br/>12-05 作废]
    R1 --> R2[CanSig 第二轮<br/>默认参数 12-07]
    R2 --> S[评分 v1.2/v1.3<br/>12-08]
    R2 --> X[外部数据下载<br/>12-08]
    X --> E[ext_pilot 运行<br/>12-08 → 12-13]
    E --> G1[g01 实验设计]
    E --> G2[g02/g03 直接检测]
    E --> G4[g04/g05 已知程序]
    S --> SUM[阶段总结<br/>12-13]
    G1 & G2 & G4 --> SUM
    R2 -.方法与流程.-> TB[T/B 图谱合并分解<br/>12-08 → ]
    TB --> GS[基因空间诊断<br/>12-14]
```

---

## 3. 方法面板与运行

### 3.1 21 个方法变体（12 个软件）

参数一律从安装的软件版本读取默认值（用户 12-07 决定）；迭代上限只提高、不降低，每个软件保留一个"纯默认"变体。逐项对照见 [参数对照表](log/2026-12-07_cansig_round2_default_params/code/docs/参数对照表.md)。

| 类别 | 变体 |
|---|---|
| scikit-learn | sklearn_fro、sklearn_fro_default、sklearn_fro_varnorm、sklearn_fro_varnorm_default、sklearn_kl、sklearn_kl_default |
| 跨种子共识 | cNMF |
| 快速 / 正则化 | RcppML |
| 主题模型 | fastTopics、fastTopics_randinit |
| 计数似然 | log1pNMF、log1pNMF_randinit、log1pNMF_long；scHPF |
| 经典 R 包 | NMF_brunet、NMF_nsNMF |
| 贝叶斯 | CoGAPS（50,000 次迭代，单次中位约 41 小时） |
| 多数据集联合 | LIGER_iNMF |
| 逐样本 + 元程序 | GeneNMF（CanSig 参数）、GeneNMF_default |
| 半监督 | Spectra（MSigDB Hallmark 先验） |

另把 CanSig 保存的 BBKNN、scalop、scVI、Harmony、GeneNMF 结果作为非 NMF / 原文锚点一起评分。CSI-GEP 在总计划 v2 中列为高优先，**还没有接入**。

### 3.2 运行规模与完成情况（截至 2026-12-14）

| 部分 | 计划 | 完成 | 说明 |
|---|---|---|---|
| CanSig 数据 | 3,638 | 3,638 | 自动检查全部通过 |
| ext_pilot（22 个场景，K = 2–12） | 8,415 | 8,415 | 12-12 补交漏提交的 359 个 K = 2 任务；Tirosh 改输入后重跑 396 个 |
| T/B 主场景（37 个来源） | 322 | 316 | 剩 T/NK fastTopics 3 个（排队）、log1pNMF_long 3 个（运行中，单次约 47–58 小时） |
| T/B g30（30 个来源，含 IG/TCR） | 322 | 240 | 运行中 |
| T/B dev（24 个开发来源） | 322 | 98 | 排队中 |
| T/B g30s（g30 + CanSig HVG 规则） | 322 | 13 | 排队中 |

收敛情况：CanSig 数据上 nsNMF 18/70 在 10,000 次上限时仍未达默认停止准则；log1pNMF 默认 100 次全部未达（其准则很严）；fastTopics 约一半 KKT 残差 > 0.01。提高迭代上限的对照显示得分基本不变。

---

## 4. 主要结果

### 4.1 CanSig 数据：16 个组合，Δk 0–2，种子中位数

评分 v1.3 = 每个患者内计算签名得分与真值签名得分的相关，减去"表达量匹配的随机基因集"零分布（另一版本再去掉一条"通用轴"），只评患者层拆半信度 ≥ 0.5 的真值（26 个中 19 个可评）。设计和问题见 [CanSig 评分分析](log/2026-12-08_cansig_scoring_analysis/README_zh.md)。

| 方法 | 新评分 S_adj（去通用轴） | 新评分（只匹配表达量） | CanSig 得分（特异性取基因） | CanSig 得分（原始载荷取基因） |
|---|---|---|---|---|
| CanSig:BBKNN | 0.51 | 0.49 | 0.63 | 0.63 |
| CanSig:scalop | 0.49 | 0.47 | 0.60 | 0.60 |
| CanSig:scVI | 0.47 | 0.45 | 0.60 | 0.60 |
| CanSig:Harmony | 0.43 | 0.40 | 0.54 | 0.54 |
| GeneNMF（我们重跑） | 0.37 | 0.33 | 0.54 | 0.54 |
| NMF_nsNMF | 0.32 | 0.26 | 0.52 | 0.34 |
| LIGER_iNMF | 0.32 | 0.24 | 0.52 | 0.59 |
| sklearn_fro_varnorm | 0.30 | 0.21 | 0.50 | 0.58 |
| sklearn_kl / cNMF | 0.28–0.29 | 0.20–0.21 | 0.50–0.51 | 0.48–0.49 |
| NMF_brunet / scHPF | 0.27 | 0.18–0.20 | 0.48–0.49 | 0.47–0.48 |
| sklearn_fro / RcppML | 0.26 | 0.17–0.18 | 0.46–0.47 | 0.43 |
| fastTopics | 0.25 | 0.16 | 0.46 | 0.46–0.47 |
| CoGAPS | 0.23 | 0.13 | 0.44 | 0.49 |
| Spectra（半监督） | 0.22 | 0.18 | 0.43 | 0.42 |
| log1pNMF（三个变体） | 0.16–0.17 | 0.06–0.07 | 0.39–0.41 | 0.48–0.50 |

完整表（含 GeneNMF_default、各 sklearn 默认变体、只用可评真值的列）见 [12-13 阶段总结第 2 节](https://github.com/XX-114514/nmf_benchmark/blob/claude/stage-summary-20261213/log/2026-12-13_stage_summary/README_zh.md)。

- 新评分与 CanSig 得分的方法排序秩相关 0.93（去通用轴）、0.87（只匹配表达量），只用可评真值时 0.96。
- 数据集之间差别很大：Ji、Neftel 0.22–0.44；Kim 0.15–0.23；Wu 0.07–0.14（与 CanSig 原文"没有方法能找回 Wu 的状态"一致）。
- 共识比单次高 0.03–0.10（新评分），CanSig 口径下几乎为 0。
- 探索实验 x01：逐患者元程序**不**比合并分解更好，"逐患者处理是 GeneNMF 得分高的原因"这一假设不成立（[x01](log/2026-12-08_cansig_scoring_analysis/07_x01_逐患者元程序验证.md)）。

### 4.2 扰动数据（G3）

三套评分从不同角度定义"找到了扰动"：

| 评分 | 真值 | 场景 | 主要发现 |
|---|---|---|---|
| g01 实验设计 | 剂量、处理时间与使用度的关系 | sci-Plex 2、Cook 4 个细胞系、Adamson（6 个） | 与 CanSig 排序基本无关（秩相关 −0.23 到 0.21）；log1pNMF 由垫底变为居前；不加权 Frobenius 小 K 时垫底，失败方式主要是"被合并" |
| g02/g03 直接检测 | 留出细胞上能否区分处理 | 11 个（含 MIX-Seq、Jiang） | CanSig 排序不能预测细胞层检测（秩相关 −0.02 / −0.43）；方差分解：真值 81%、K 4%、方法 0.4%；NMF 与 PCA 相当（K 8–12：0.39 对 0.41）。12-11 撤回"基因层面有关"的说法（只由 log1pNMF、Spectra 造成） |
| g04/g05 已知程序 | 受扰动细胞中已知程序能否被找到（Hallmark / 实验自身 DE 基因 / Jiang 作者基因表三种来源并列） | 11 个、66 个已知程序、4,331 次运行 | 三种来源排序基本一致；Frangieh IFNγ 除不加权 Frobenius 外各方法都能找到；单样本 K 2–4 时 cNMF 0.58、scHPF 0.56 对 sklearn_fro 0.19、RcppML 0.16；多细胞系场景 GeneNMF 0.63，其余 0.25–0.37；只在少数细胞里关掉的程序（Jiang IFN）几乎找不到 |

详见 [扰动评分](log/2026-12-09_perturbation_scoring/README_zh.md)、[直接检测](log/2026-12-09_perturbation_scoring/03_扰动数据直接检测结果.md)、[已知程序评价](log/2026-12-09_known_program_eval/README_zh.md)；全部方法和评分的数学定义见 [数学逻辑](log/2026-12-09_known_program_eval/02_数学逻辑.md)。

**合起来的读法**：在 CanSig 数据上排名靠前，不代表在扰动数据上更能找到真实程序；处理和 K 远比方法重要。log1pNMF 是两边分歧最大的方法：能把受处理的细胞分出来，但程序的基因签名不够特异。

### 4.3 泛癌 T/NK、B/浆细胞图谱（不打分，只看运行行为和基因空间）

把 CanSig 第二轮的 15 个快速变体搬到全量图谱上合并分解（K = 4–20）。详见 [T/B 图谱报告](https://github.com/XX-114514/nmf_benchmark/blob/claude/tb-atlas-truth-gene-space/log/2026-12-14_tb_atlas_pooled_nmf/README_zh.md)。

- **计算成本**：T/NK 上 scHPF 峰值内存随 K 线性增长（约 22 GB / K，K = 20 约 460 GB）；fastTopics 只能单线程（多线程段错误），单次 23–37 小时；log1pNMF_long 单次约 47–58 小时。线性代数类方法（sklearn_fro、RcppML、LIGER）在 T/NK 上中位约半小时，最长 2.4 小时。
- **基因空间诊断（12-14）**：当前 HVG 规则（每个来源内 log1p CP10k 的原始方差）对稀疏计数实际等于检出率过滤——检出率 > 10% 的候选基因几乎全进，< 3% 的一个不进。MKI67、TOP2A、NK、Type 17、生发中心标记的检出率都在 1–6%，所以被漏掉。CanSig 线没有这个问题（scanpy seurat 规则按样本分批；恶性细胞增殖比例高）。换成 CanSig 规则后，增殖标记 4→11/12、NK 4→10/10，但上皮、基质、髓系污染基因也大量进入，与原输入只重合约 1/3。
- **试算（主场景 316 个运行、3,356 个程序）**：高丰度管家基因轴占 T/NK 程序的 23%、B 的 14%；B 场景里 fastTopics、scHPF 约一半程序集中在单个来源；热休克程序在同样本 T 与 B 之间强共变（Spearman 0.79–0.88），提示样本层因素；区分方法的是难的程序（干扰素、增殖、naive/Tcm）。

---

## 5. 工程与流程上的教训

| 事件 | 处理 |
|---|---|
| 第一轮 CanSig 实验沿用了 T/NK 预实验的缩短参数（CoGAPS 2,000 对默认 50,000 次迭代；cNMF 20 对 100 次分解），12 个软件中 6 个与默认不符 | 12-07 全部作废重跑；之后每次运行前从安装版本读默认值并列对照表 |
| Tirosh 少突胶质瘤：HVG 在全部周期细胞上选，NMF 只用 G1 细胞，SPC24 在输入里整行为 0，R 的 NMF 包和 log1pNMF 报错（77 个任务） | 用户 12-13 选方案 A：去掉全零基因（3,999 个），该数据集全部方法重跑 |
| Slurm 作业运行中修改脚本导致任务读到半截脚本 | 作业运行期间不改 `methods/` 和任务表 |
| 提交上限截断（359 个 K = 2 任务从未提交）、节点 `/tmp` 写满导致 cNMF 失败 | 补交；运行完毕后按任务表逐行核对 |
| CoGAPS 无法断点续跑，单次 1–4 天 | 放 long 分区，按 Slurm 时限倒排 |

---

## 6. 结论里必须一起说明的问题

- **循环论证**：CanSig 的真值签名本身由某些方法推导（Neftel：scalop；Ji：CCA；Kim：Monocle2；Wu：scalop 变体）；Spectra 以 Hallmark 为先验，在 Hallmark 来源上也是循环的。
- **可评真值有限**：信度下限 0.5 排除了 26 个真值中的 7 个，其中 3 个卡在边界（0.44–0.48）；Kim 只剩 1 个真值，Wu 4 不可评。这个下限是否保留，用户尚未决定。
- **零分布偏宽松**：随机基因集没有共表达结构；没有多重校正和显著性检验，方法之间 0.01–0.03 的差别不能当真。"通用轴"的性质未验证。
- **比较不完全对等**：GeneNMF 输出的元程序个数不严格等于 K，且没有 W、H。
- **混杂**：Frangieh 的条件与测序通道完全重合，IFNγ 组测序深度更低。
- **输入只有 4,000 个 HVG**：很多数据库签名基因不在输入里（例：sci-Plex 2 中 Hallmark p53 200 个基因只有 22 个在）。
- **T/B 图谱的开发 / 留出划分**：主场景用了全部来源（含 13 个留出来源），已不是干净的留出；dev 场景补做这一检验。

---

## 7. 用户已做的决定（按时间）

| 日期 | 决定 |
|---|---|
| 12-03 | TME 区室选成纤维并纳入补充来源；GeneNMF 两种口径都报告；纳入 scHPF 与 Spectra |
| 12-04 | 恶性细胞和 TME 两条线都做，先按 CanSig 恶性细胞数据推进 |
| 12-07 | 参数一律用各软件默认值；第一轮全部作废重做 |
| 12-08 | 新评分两种基线都报告；筛查和冗余规则按 Claude 推荐；全部运行重算；补做筛查（信度下限）；外部数据先用可直接使用的部分 |
| 12-08 | T/B 图谱：用全部细胞（含留出来源）；简化轨道（Spectra、brunet、nsNMF、CoGAPS）暂不跑；不打分 |
| 12-09 | 扰动评价改为"找到已知程序的概率"；IFN 例子用 Frangieh 2021；三种真值来源并列 |
| 12-11 | T/NK fastTopics 改 long 分区；开发 / 留出划分暂不重划 |
| 12-12 | 补交漏提交的任务并重算评分 |
| 12-13 | Tirosh 采用方案 A；T/B 去掉 7 个缺 IG/TCR 的来源，另开 g30 场景 |
| 12-14 | T/B 不做半合成植入，真值只用文献和外部数据；另跑 dev 场景；新开 g30s 场景（CanSig HVG 规则），主场景和 g30 保留作对照 |

---

## 8. 下一步与待决定事项

**正在进行**

1. T/B 图谱 g30、dev、g30s 三个场景的运行（共 966 个任务，已完成 351 个）。
2. 6 个外部文献签名类场景（gojo、venteicher、tirosh、filbin、raghavan、vangalen）的评分：运行已全部完成，真值签名需整理成评分脚本可读的格式。

**计划中、尚未开始**

1. 总计划 v2 的模拟层：生成器 C、基因缩放消融（P1）、原理消融（P3）——目前全部结论都来自真实数据，没有完全已知的真值。
2. 接入 CSI-GEP。
3. CoGAPS 在外部数据集上的运行（任务表已备好，未提交；单次 1–4 天）。
4. T/B 图谱的外部真值：优先 Kang 2018（IFN-β）、Szabo 2019（T 细胞静息 / 激活）、Hao 2021（CITE-seq），其次 Yost 2019。

**待用户决定**

1. 新评分的信度下限 0.5 是否保留。
2. 扰动的稀释实验（把受处理细胞按 50 / 20 / 5 / 1% 混入对照，画检出概率曲线），需要新的 NMF 运行。
3. T/B 图谱外部真值数据的范围和顺序，以及获取方式待核实的数据是否申请。
4. 未合并的分支（`claude/stage-summary-20261213`、`claude/tb-atlas-truth-gene-space`、本报告所在分支）的 PR。

**希望与老师讨论的问题**

1. 真实数据上"方法几乎不决定能不能找到扰动"（方法占方差 0.3%），这是否意味着论文主线应从"方法比较"转向"数据条件和 K 决定什么"？
2. 在 CanSig 数据上整合 + 聚类方法稳定领先 NMF。在评分本身基于离散状态签名的前提下，这个比较对 NMF 是否公平？是否需要只评连续程序的指标？
3. 模拟层（生成器 C）是否仍按计划 v2 作为主证据，还是以扰动数据作为主要真值、模拟只做机制解释？
4. T/B 图谱上 HVG 规则的取舍（标记覆盖 vs 污染基因）是否应作为一个独立的评测因素写进论文？

---

## 9. 文件索引

| 内容 | 位置 |
|---|---|
| 项目总计划 v2 | [log/2026-12-03_project_plan_v2_zh.md](log/2026-12-03_project_plan_v2_zh.md) |
| T/NK 工程预实验（12-04） | [pilots/2026-12-04_TNK_engineering_pilot_zh.md](pilots/2026-12-04_TNK_engineering_pilot_zh.md) |
| CanSig 第一轮（已作废，仅存档） | [log/2026-12-05_cansig_nmf_pilot/](log/2026-12-05_cansig_nmf_pilot/README_zh.md) |
| CanSig 第二轮（默认参数） | [log/2026-12-07_cansig_round2_default_params/](log/2026-12-07_cansig_round2_default_params/README_zh.md) |
| CanSig 评分分析与新评分 | [log/2026-12-08_cansig_scoring_analysis/](log/2026-12-08_cansig_scoring_analysis/README_zh.md) |
| 外部真值数据下载与核查 | [log/2026-12-08_external_truth_data/](log/2026-12-08_external_truth_data/README_zh.md) |
| 外部数据集上的运行 | [log/2026-12-08_ext_pilot_runs/](log/2026-12-08_ext_pilot_runs/README_zh.md) |
| 扰动数据评分（g01–g03） | [log/2026-12-09_perturbation_scoring/](log/2026-12-09_perturbation_scoring/README_zh.md) |
| 已知程序评价（g04–g05）与数学逻辑 | [log/2026-12-09_known_program_eval/](log/2026-12-09_known_program_eval/README_zh.md) |
| 12-13 阶段总结（CoGAPS 补齐、全量重算） | [分支 claude/stage-summary-20261213](https://github.com/XX-114514/nmf_benchmark/blob/claude/stage-summary-20261213/log/2026-12-13_stage_summary/README_zh.md) |
| T/B 图谱合并分解、真值与基因空间 | [分支 claude/tb-atlas-truth-gene-space](https://github.com/XX-114514/nmf_benchmark/blob/claude/tb-atlas-truth-gene-space/log/2026-12-14_tb_atlas_pooled_nmf/README_zh.md) |
| 完整工作日志 | [log/work_log_zh.md](log/work_log_zh.md) |

## 参考文献

- Barkmann F, et al. CanSig benchmarks methods for reproducible cancer cell state discovery from single-cell transcriptomic data. *Cancer Res* 2026; 86(4): 873–88. doi:10.1158/0008-5472.CAN-25-0940.
- Frangieh CJ, et al. Multimodal pooled Perturb-CITE-seq screens in patient models define mechanisms of cancer immune evasion. *Nat Genet* 2021. doi:10.1038/s41588-021-00779-1.
- Kotliar D, et al. Identifying gene expression programs of cell-type identity and cellular activity with single-cell RNA-Seq (cNMF). *eLife* 2019.
- Gavish A, et al. Hallmarks of transcriptional intratumour heterogeneity across a thousand tumours. *Nature* 2023.
- 其余方法和数据集的文献见[主页参考文献](README_zh.md#参考文献)及各分报告。
