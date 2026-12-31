# NMF Benchmark：在跨患者、跨来源的单细胞数据中发现可复现的基因程序

[English](README.md) | **中文** · [项目日志](log/README_zh.md)

> 进度汇报 · 更新于 2026-12-04 · Xin Xiong
>
> **当前阶段**：确定研究问题与方法设计；benchmark 尚未正式运行，下文没有任何性能结论。
>
> **最新（2026-12-14）**：阶段性报告 [英文完整版（含图）](STAGE_REPORT.md) · [中文简版](STAGE_REPORT_zh.md) · [图表说明](STAGE_REPORT_FIGURES_zh.md)：CanSig 与扰动数据上的方法逻辑、参数、评分和结果，以及 T/B 图谱的计划。
>
> **新增（2026-12-04）**：[工程预实验：12 种 NMF 方法在肿瘤浸润 T/NK 细胞上的试运行](pilots/2026-12-04_TNK_engineering_pilot_zh.md)。所有方法已能在真实数据上端到端运行；这次检验的是流程和计算成本，不是方法性能。

---

## 1. 背景与研究范围

### 1.1 NMF 在做什么

把非负表达矩阵 $X$（基因 × 细胞）分解为两个非负矩阵：

$$X_{g \times n} \approx W_{g \times K}\, H_{K \times n}, \qquad W \ge 0,\; H \ge 0$$

- **$W$（基因载荷 / spectra）**：每一列是一个**基因程序**（gene expression program / signature），表示哪些基因以什么权重共同变化。
- **$H$（usage / 活性）**：每个细胞对 K 个程序的连续使用量。
- 因为只能**相加、不能相消**，NMF 得到的是“部件式”的分解：一个细胞可以同时使用多个程序（例如“细胞类型身份程序 + 细胞周期程序 + 干扰素应答程序”）。

### 1.2 NMF 已被广泛用于跨样本、跨来源的细胞状态发现，包括 TME

用 NMF 发现基因程序**并不是**一个新问题，也不局限于恶性细胞。与本项目相关的工作：

| 研究 | 做了什么 | 在本项目中的用途 |
|---|---|---|
| Gavish et al., *Nature* 2023（3CA） | 在每个肿瘤内做 NMF，再跨 1,000 多个肿瘤聚类成 meta-program；并把分析扩展到**六种常见的非恶性细胞类型**，用这些程序研究 TME 中细胞之间的关系 | 各谱系程序的参考；S2（逐样本 + 共识）策略的来源 |
| Chapple et al., *Genome Biol* 2024（acNMF） | 在**同时包含恶性、免疫、基质和内皮细胞**的矩阵上运行 cNMF；用拆半复现和基于可复现性的方式选择 K；发现数据集中得到 41 个程序（32 个细胞类型 / 状态，7 个活性程序）；在模拟数据上与 iNMF、scVI、SignatureAnalyzer 比较 | **最接近的已有工作**：全 TME 分解、rank 选择、共识，以及一个小规模方法比较 |
| Kotliar et al.（TCAT/starCAT） | 在多个 T 细胞数据集上逐数据集运行 cNMF，再跨数据集聚类 | T 细胞程序参考；S3（逐来源 + 共识）策略的来源 |
| Zheng et al., *Science* 2021 | 泛癌 T 细胞图谱：316 位供者、21 种癌症；T 细胞组成模式和多条耗竭路径（非 NMF） | 独立于 NMF 的 T 细胞状态外部参考 |
| Cheng et al., *Cell* 2021 | 泛癌肿瘤浸润髓系细胞图谱，包括 TAM 和 DC 的不同状态（非 NMF） | 髓系状态的外部参考 |
| Barkley et al., *Nat Genet* 2022 | 15 种癌症中反复出现的癌细胞基因模块，并与 TME 细胞类型关联 | 恶性细胞模块参考 |

NMF 用于第二个层次——**多细胞模块**——的研究要少得多，而且输入矩阵不同：EcoTyper（*Cell* 2021）先在各谱系内定义细胞状态，再在约 6,000 个肿瘤中寻找共同出现的状态组合（ecotype）；CoVarNet（*Nature* 2025）在 scRNA-seq 数据中发现细胞模块，并在空间转录组中重现。

| | 层次一：基因程序 / 细胞状态（**本项目**） | 层次二：多细胞模块（**后续工作**） |
|---|---|---|
| 输入矩阵 | 基因 × 细胞 表达矩阵 | 样本 × 细胞状态 丰度矩阵，或空间邻域组成 |
| NMF 得到什么 | 基因程序（W）及其在细胞中的活性（H） | 在样本或空间中共同出现的细胞状态组合 |
| 代表工作 | 3CA、cNMF/acNMF、TCAT、Barkley et al.；EcoTyper 的细胞状态定义步骤 | EcoTyper 的 ecotype、CoVarNet 的细胞模块 |
| 应用程度 | 广泛，涵盖恶性细胞和各 TME 谱系 | 研究较少 |

层次二以层次一的结果为输入：如果细胞状态在跨来源、跨样本时不可复现，在此基础上得到的模块也不可靠。所以本项目聚焦**层次一**。

### 1.3 仍未解决的问题

上述每项研究都只选了**一种**流程和各自的规则：逐肿瘤、逐数据集还是合并后分解；K 怎么选；共识怎么做；技术程序和来源特异程序怎么过滤。这些选择很少在同一数据上被正面比较。acNMF 最接近，但它的比较只在模拟数据上进行，并用硬性细胞标签给程序打分；CanSig（第 3 节）比较了整合策略，但只有一个 NMF 方法，也只看恶性细胞。

因此本项目的贡献**不是**首次发现 TME 程序，而是**评估这些程序背后的方法学选择**在跨来源、跨样本时的表现。上面已发表的程序和图谱（3CA 非恶性 meta-program、TCAT、Zheng et al.、Cheng et al.）作为外部参考（第 1 层），评估不完全依赖 NMF 自己生成的签名。

### 1.4 NMF 的固有问题，使这些选择变得重要

1. **解不唯一、依赖初始化**：不同随机种子会得到不同的 W，所以需要共识（cNMF 跨种子取共识）。
2. **K 需要人为选择**：程序会随 K 分裂或合并。
3. **损失函数与输入变换**：Frobenius 还是 KL/Poisson 损失？输入用计数、log1p 还是方差标准化？这些选择直接改变得到的程序。
4. **批次和患者效应**：在多患者合并数据上，患者特异的表达（如 CNV 驱动的表达）可能被学成假的“共享程序”。

---

## 2. 核心问题

> **在跨患者、跨来源的单细胞数据中用 NMF 发现可复现的基因程序时，结果主要取决于 NMF 模型本身，还是取决于多样本的整合方式？每种组合在什么数据条件下会失效？**

拆成三个可量化的子问题：

- **准确性**：能否找回已知程序？是否会产生假的共享程序（来源特异、技术、双细胞程序）？
- **可复现性**：跨随机种子、跨 K、跨患者下采样、跨数据集是否稳定？
- **可用性**：程序能否在患者层面得到可靠的读出，并与生物学或临床变量关联？

---

## 3. 相关工作：CanSig（Barkmann et al., *Cancer Research* 2026）

**CanSig Benchmarks Methods for Reproducible Cancer Cell State Discovery from Single-Cell Transcriptomic Data**
Barkmann F, Yates J, Czyż P, Kraft A, Glettig M, Beerenwinkel N, Boeva V. *Cancer Res* 2026; 86(4): 873–88. [doi:10.1158/0008-5472.CAN-25-0940](https://doi.org/10.1158/0008-5472.CAN-25-0940) · [benchmark 文档](https://boevalab.github.io/CanSig-benchmark) · [代码](https://github.com/BoevaLab/CanSig-benchmark)

> 本节图片未经修改（从文章页面整张裁出），转载自 Barkmann et al., *Cancer Res* 2026，遵循 [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/) 许可。图下说明为本人的简短概括。

### 3.1 他们回答的问题

不同研究报告的癌细胞共享转录状态签名常常难以复现，而且说不清差异来自生物学本身还是分析方法。CanSig 问的是：**跨患者联合分析恶性细胞时，用哪种整合策略最能找到可复现、有临床意义的共享状态？**

### 3.2 设计

- **规模**：13 个方法、12 个 scRNA-seq 数据集、5 种癌症（胶质母细胞瘤、乳腺癌、肺腺癌、横纹肌肉瘤、皮肤鳞癌）、185 位患者、约 17.4 万个恶性细胞。数据来自 Curated Cancer Cell Atlas（3CA）。
- **两类策略**（图 1A）：
  - *早期整合*（11 个方法：BBKNN、CCA、Combat、Dhaka、fastMNN、Harmony、ldvae、MNC、rPCA、Scanorama、scVI）：先把所有患者整合到共享潜空间，再用 Leiden 聚类和差异表达（每个簇取 top 50 基因）得到签名。
  - *晚期整合*（GeneNMF、scalop）：先在每个患者内部找程序，再聚合成 meta-program。
- **两个评估阶段**：
  1. *整合质量*（图 1B）：scIB 的批次校正分和生物信号保留分，总分 = 0.6 × 生物保留 + 0.4 × 批次校正；每个细胞按得分最高的金标准签名打标签。
  2. *签名发现*（图 1C），分别在 k、k+1、k+2 个签名下运行（k 为已发表状态数）：
     - **重找回**已发表状态（如 Neftel 的四种 GBM 状态）。他们提出了*基因表达签名分数*：在细胞层面计算每个金标准签名得分与最匹配的发现签名得分之间的 Spearman 相关，若该发现签名同时与其他金标准签名相关则扣分；
     - **跨数据集可复现性**：在同癌种的独立数据集中检验；另有把各方法自己的签名当参照的“一致性”分数，不依赖已发表签名；
     - **临床相关性**：在 TCGA bulk 数据中检验生存、淋巴结转移和治疗应答；
     - 另外评估了**样本效率**（5–20 位患者）、**对稀疏性的稳健性**和**运行时间 / 内存**。

![CanSig 图 1](figures/cansig_fig1.png)

*图 1（Barkmann et al. 2026）。CanSig 概览。**A**：早期与晚期整合及所测方法。**B**：第一阶段，用 scIB 指标评估整合质量。**C**：第二阶段，所用数据集，以及用签名分数、marker 重叠、bulk 打分和生存分析评估发现的签名。*

### 3.3 主要发现

**签名重找回、样本量、稀疏性与成本（图 3）**

- 重找回已发表状态的总体最佳方法是 BBKNN（平均排名 2.9），其次是 **GeneNMF** 和 fastMNN。
- scalop 在它被开发时所用的数据（Neftel Smart-seq2）上表现很好，在其他数据上较差；没有方法能找回 Wu et al. 的乳腺癌状态。
- 在 5–20 位患者时，BBKNN 和 fastMNN 已经稳定；晚期整合方法（GeneNMF、scalop）随患者数增加而改善。
- 大多数方法能承受与表达水平相关的真实 dropout，但在均匀 dropout 下都会变差；晚期整合需要更多内存和时间。

![CanSig 图 3](figures/cansig_fig3.png)

*图 3（Barkmann et al. 2026）。**A**：各方法 × 数据集在 k、k+1、k+2 下的重找回分数。**B–C**：单个签名的分数（Neftel SS2、Ji）。**D**：样本效率。**E**：模拟稀疏性。**F**：运行时间与内存。*

**跨数据集可复现性（图 4）**

- 在外部数据集中重找回已发表状态对所有方法都很难；BBKNN 和 scVI 最好，其次是 scalop。肺腺癌中一个稀有状态（ts3）没有任何方法能找回。
- 以各方法自己的签名为参照时，**GeneNMF 和 MNC 在同癌种数据集之间最可复现**；但 GeneNMF 的签名最难被*其他*方法找回。

![CanSig 图 4](figures/cansig_fig4.png)

*图 4（Barkmann et al. 2026）。**A–B**：在外部胶质母细胞瘤和肺腺癌数据集中重找回已发表状态。**C**：跨方法一致性。**D–E**：各方法自身签名的跨数据集一致性。*

**临床相关性（图 5）**

- 在 TCGA 胶质母细胞瘤中，**GeneNMF** 的签名与生存关联最强（平均排名第一），BBKNN 第二。
- 在 TCGA 肺腺癌中，BBKNN 在生存和治疗应答上排名第一，fastMNN 在淋巴结转移上第一，GeneNMF 在生存上排名最后。

![CanSig 图 5](figures/cansig_fig5.png)

*图 5（Barkmann et al. 2026）。发现的签名与 TCGA 胶质母细胞瘤（**A**）和肺腺癌（**B**）生存的关联，以及与肺腺癌淋巴结转移（**C**）和治疗应答（**D**）的关联。*

**总体建议**：Harmony、fastMNN、MNC 和 BBKNN 最稳定；早期整合适合小队列（约少于 10 位患者），Harmony 和晚期整合在大队列中更稳。

### 3.4 借鉴什么，以及留下的空白

CanSig 中唯一的 NMF 代表 GeneNMF 在不同任务上表现差异很大：重找回、跨数据集一致性和 GBM 生存上名列前茅，但在肺腺癌生存上排名最后，跨方法一致性也较弱。CanSig 无法判断这来自 NMF 本身、GeneNMF 的逐样本设计，还是参数设置——这正是本项目要拆开的问题。

| CanSig | 本项目 |
|---|---|
| 比较**整合策略**，NMF 只有 GeneNMF 一个代表 | 比较 NMF **引擎 × 整合策略** |
| 输出**离散状态**：每个细胞归到得分最高的状态（作者也承认状态具有可塑性，这是局限） | 输出**连续、可重叠的基因程序** |
| 只看**恶性细胞** | 扩展到 **TME**（T/NK、髓系等） |
| **没有模拟数据**（留作未来工作）；部分金标准由被测方法得出，存在循环性 | 第 0 层用带已知真值的模拟和半合成数据 |
| **未评估**签名在重采样 / 下采样下的稳定性（作者列为局限） | 跨种子、跨 K、患者下采样的稳定性是核心评估维度 |
| 不涉及 K 选择、初始化、损失函数和输入变换 | 作为 NMF 专属的评估维度 |

**借鉴的部分**：两阶段、三轴的评估框架（重找回、可复现、临床相关）；基因表达签名分数；以自身签名为参照的一致性分数；样本量和稀疏性实验；在 k、k+1、k+2 下评估；以 CanSig 推荐的流程（Harmony/BBKNN + Leiden + 差异表达）作为非 NMF 基线。他们的数据集（来自 3CA）和 API 可以直接复用。


---

## 4. 方法设计

### 4.1 两个因素

```mermaid
flowchart LR
    D[多患者 / 多来源 scRNA-seq] --> S{整合策略}
    S --> S1[S1 合并后一次分解]
    S --> S2[S2 逐样本 NMF + 跨样本共识]
    S --> S3[S3 逐来源 NMF + 跨来源共识]
    S --> S4[S4 联合分解 LIGER iNMF]
    S1 & S2 & S3 --> E{NMF 引擎}
    E --> E1[sklearn NMF]
    E --> E2[RcppML]
    E --> E3[cNMF]
    E --> E4[log1pNMF]
    E --> E5[CoGAPS]
    E1 & E2 & E3 & E4 & E5 & S4 --> P[基因程序 W]
    P --> M[统一评估]
```

**因素 A：NMF 引擎**（单次分解所用的模型和实现）

| 引擎 | 特点 |
|---|---|
| sklearn NMF | Frobenius / KL 损失，作基线 |
| RcppML | 快速，带正则化 |
| cNMF | 跨**随机种子**取共识，自带 K 选择 |
| log1pNMF | 面向计数数据的似然 |
| CoGAPS | 贝叶斯 NMF |

**因素 B：整合策略**（多样本结果如何合并）

| 策略 | 做法 | 文献代表 |
|---|---|---|
| S1 合并 | 一个谱系的全部细胞一起分解（可选 Harmony 校正后的输入） | 常见做法 |
| S2 逐样本 + 共识 | 每个样本取 K = 4–9 分别分解 → 保留跨 K 复现的程序 → 跨样本聚类为 meta-program | Gavish et al. 2023（3CA）、GeneNMF |
| S3 逐来源 + 共识 | 每个数据集单独跑 → 跨数据集聚类；只在单一来源出现的程序视为来源特异 | TCAT/starCAT |
| S4 联合分解 | 共享 W，同时保留数据集特异部分 | LIGER（iNMF） |

> 注意两种“共识”的区别：cNMF 的共识是**跨随机种子**的，用来解决初始化问题；S2/S3 的共识是**跨样本或来源**的，用来区分共享程序和样本特异程序。S2/S3 是一层外壳，可以套在任何引擎外面。

**对照组**：GeneNMF（S2 的现成实现）；CanSig 推荐的 Harmony/BBKNN + Leiden + 差异表达（非 NMF 基线）。

### 4.2 固定不变的设置（保证公平）

- 相同的细胞、相同的基因全集；HVG 选择方式作为次要因素单独测试
- 相同的 K 网格；每个组合跑多个随机种子
- 相同的后处理：程序取 top-50 基因，跨 K 复现阈值和 meta-program 聚类规则统一
- 在发现之前冻结所有阈值，不根据下游结果调参

### 4.3 三层数据

| 层级 | 数据 | 真值 | 回答的问题 |
|---|---|---|---|
| **第 0 层：模拟** | 已知真值的合成数据：身份程序、连续状态程序、重叠程序、稀有程序、来源特异程序、技术程序（线粒体） | 完全已知 | 找得准吗？会产生假的共享程序吗？在什么条件下失效？ |
| **第 1 层：参照** | 恶性细胞：Neftel GBM 及 CanSig 使用的数据集；TME 各谱系：3CA 非恶性 meta-program、TCAT 的 46 个 T 细胞 cGEP，以及 Zheng et al.（T 细胞）和 Cheng et al.（髓系）图谱 | 公认程序 | 结论能推广到真实数据吗？能否与 CanSig 对比？ |
| **第 2 层：应用** | 泛癌 TME 数据（先 T/NK，再髓系），留出锁箱来源 | 无 | 能跨来源复现吗？患者层面可用吗？ |

由于完全模拟的 scRNA-seq 数据可能不够真实（这也是 CanSig 没有使用模拟数据的原因之一），第 0 层还包括半合成数据：把已知程序加入真实表达矩阵中。

模拟数据中系统地改变：患者数（5 / 10 / 20 / 40）、每个样本的细胞数（100–1000）、批次强度、程序的稀有度和重叠程度。

### 4.4 评估指标

| 维度 | 指标 | 数据层 |
|---|---|---|
| 准确性 | W 和 H 与真值的匹配（余弦 / Spearman）；CanSig 式签名重找回分数 | 0、1 |
| 假程序 | 来源特异、技术、双细胞程序被当作共享程序的比例 | 0、2 |
| 稳定性 | 跨种子、跨 K、患者下采样后的程序一致性 | 0、1、2 |
| 可复现性 | 跨数据集 / 锁箱来源的程序匹配率 | 1、2 |
| 可用性 | 患者层面的拆半可靠性（Spearman-Brown 校正）；身份程序与状态程序的分离 | 2 |
| 成本 | 运行时间、峰值内存 | 全部 |

### 4.5 执行顺序

1. **第 0 层**：在模拟数据上跑完整的析因设计（5 个引擎 × S1–S3，加上 S4），筛选组合，画出“策略优劣 vs 患者数 / 批次强度”的曲线。
2. **第 1 层**：保留 4–6 个组合，在 Neftel GBM 和 TCAT 参照的 T 细胞数据上验证。
3. **第 2 层**：保留 2–3 个组合，应用于泛癌 TME 数据，最后才打开锁箱来源。

**预期产出**：不是“X 方法最好”，而是“在什么样的数据条件下，用哪种引擎配哪种整合策略”的使用建议。

---

## 5. 当前进度与下一步

**已完成**
- 确定研究范围：只评估基因程序
- 调研了恶性细胞和 TME 各谱系中已有的 NMF 程序发现工作（3CA、acNMF、cNMF、TCAT、Barkley et al.、EcoTyper、GeneNMF）以及谱系图谱（Zheng et al.、Cheng et al.），以及它们认定“可靠程序”的标准。共同原则是：在分析单位内发现、以跨单位复现作为认定依据、显式过滤技术程序和双细胞程序
- 调研 CanSig 并确定本项目与它的差异
- TME 试点中已有一个带真值的模拟器原型，以及逐来源发现的流程；合成数据验证通过（只说明代码按设计工作）
- **真实数据工程预实验（2026-12-04）**：12 种 NMF 方法（scikit-learn ×3、cNMF、RcppML ×2、fastTopics、log1pNMF、CoGAPS、NMF brunet/nsNMF、LIGER iNMF）通过统一接口，在 4 个肿瘤样本的 T/NK 细胞上运行。154/154 个任务全部完成、无一出错，每个任务内存都在 1 GB 以内。程序在生物学上合理，同时发现了正式运行前需要修正的三个问题 → [详情](pilots/2026-12-04_TNK_engineering_pilot_zh.md)

**下一步（按顺序）**
1. 扩展模拟器：加入重叠程序、稀有程序，以及患者数和批次强度参数
2. 为每个引擎写统一接口（输入 AnnData，输出 W、H），并实现 S2/S3 的共识外壳
3. 在第 0 层跑小规模的预实验，确认流程跑通、估计计算成本

**希望与老师讨论的问题**
1. 只聚焦基因程序的范围是否合适？
2. 在 S1–S4 之外，是否还应加入别的整合方式，例如对 Harmony 校正后的非负表达做 NMF？
3. 第 1 层参照数据的选择：除了 Neftel GBM 和 TCAT，是否有更合适的、有公认程序的 TME 数据？
4. 计数似然模型（log1pNMF、KL）和 Frobenius 损失的比较，是否值得作为单独的一条主线？

---

## 参考文献

- Barkmann F, et al. CanSig benchmarks methods for reproducible cancer cell state discovery from single-cell transcriptomic data. *Cancer Res* 2026; 86(4): 873–88. doi:10.1158/0008-5472.CAN-25-0940.
- Lee DD, Seung HS. Learning the parts of objects by non-negative matrix factorization. *Nature* 1999.
- Kotliar D, et al. Identifying gene expression programs of cell-type identity and cellular activity with single-cell RNA-Seq (cNMF). *eLife* 2019.
- Kotliar D, et al. TCAT / starCAT: reproducible T cell gene expression programs across datasets.
- Gavish A, et al. Hallmarks of transcriptional intratumour heterogeneity across a thousand tumours. *Nature* 2023.
- Barkley D, et al. Cancer cell states recur across tumor types and form specific interactions with the tumor microenvironment. *Nat Genet* 2022.
- Luca BA, et al. Atlas of clinically distinct cell states and ecosystems across human solid tumors (EcoTyper). *Cell* 2021.
- Neftel C, et al. An integrative model of cellular states, plasticity, and genetics for glioblastoma. *Cell* 2019.
- Chapple RH, et al. An integrated single-cell RNA-seq map of human neuroblastoma tumors and preclinical models uncovers divergent mesenchymal-like gene expression programs (acNMF). *Genome Biol* 2024; 25: 161.
- Zheng L, et al. Pan-cancer single-cell landscape of tumor-infiltrating T cells. *Science* 2021; 374: abe6474.
- Cheng S, et al. A pan-cancer single-cell transcriptional atlas of tumor infiltrating myeloid cells. *Cell* 2021.
- CoVarNet: Nature 2025, https://www.nature.com/articles/s41586-025-09053-4 ; code https://github.com/QiangShiPKU/CoVarNet
- Welch JD, et al. Single-cell multi-omic integration compares and contrasts features of brain cell identity (LIGER). *Cell* 2019.
- Stein-O'Brien GL, et al. Decomposing cell identity for transfer learning across cellular measurements, platforms, tissues, and species (CoGAPS). *Cell Syst* 2019.
- DeBruine ZJ, et al. Fast and robust non-negative matrix factorization for single-cell experiments (RcppML). *bioRxiv* 2021.
- GeneNMF: https://github.com/carmonalab/GeneNMF
