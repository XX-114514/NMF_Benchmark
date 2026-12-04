# 2026-12-04｜NMF 基因程序发现：肿瘤应用、CanSig 参考真值与多样本模型调研

> 状态：文献调研与研究设计备忘，非新的计算结果。依据 2026-12-04 关于 CanSig、AC-like、TME 和 NMF 方法的讨论；关键文献附原文链接。未运行新实验、未修改代码、配置或已冻结的评估规则。建议供后续项目设计评审，不代表已经采纳。
>
> [返回日志目录](README_zh.md) · [完整工作日志](work_log_zh.md)

## 0. 核心发现

1. 癌症单细胞 gene expression program (GEP) discovery 不等于 cNMF。普通 NMF、跨 K 聚合、iNMF、CoGAPS、ARD-NMF、GMDF 和概率矩阵分解均有应用先例。
2. Consensus 是处理分解不稳定性的策略，与损失函数、统计模型、优化器和跨样本约束属于不同维度。
3. CanSig 的恶性细胞任务是已有细胞身份条件下的状态发现，不是恶性鉴定，也不是全 TME 的身份—功能解耦任务。
4. LIGER 已有充分的数据整合评测；GMDF 和 acNMF 进一步提供与 gene program recovery 直接相关的先例。不能把「首次 benchmark iNMF」或「首次比较共享与特异性程序恢复」作为创新声明。
5. 项目更适合定位为 assumption-aware benchmark：在可识别性、噪声、样本异质性和跨谱系条件下，比较不同分解假设对生物学程序恢复的影响。

## 1. CanSig 与真实数据参考真值

### 1.1 恶性细胞来源与任务边界

[Barkmann et al., Cancer Research, 2026, CanSig](https://doi.org/10.1158/0008-5472.CAN-25-0940) 比较 13 种方法，涉及 12 个数据集、5 种癌症、185 位患者和约 174,000 个恶性细胞。除 RMS 外，数据来自 [Curated Cancer Cell Atlas (3CA)](https://www.weizmann.ac.il/sites/3CA/)。

[公开预处理代码](https://boevalab.github.io/CanSig-benchmark/_modules/scripts/preprocessing/preprocessing.html) 中的 subset_malignant 函数利用已有 malignant 或 cell_type 字段进行筛选，而非重新执行 CNA 推断。3CA 的上游整理则涉及原作者注释、marker 和 CNA 检查，详见 [3CA Methods](https://www.weizmann.ac.il/sites/3CA/methods)。原始恶性注释的可信度仍取决于各数据集，不应视为无误差真值。

细胞周期筛选和其他 QC 应按具体分析配置复核；不能根据通用预处理函数推断所有分析均剔除了 S/G2M 细胞。

### 1.2 AC-like 的参考程序来源

[Neftel et al., Cell, 2019](https://doi.org/10.1016/j.cell.2019.06.024) 先鉴定 GBM 恶性细胞，再在患者内进行层次聚类和差异表达，跨患者聚类相似 signatures，提取 meta-modules。四类主要恶性状态为 AC-like、MES-like、NPC-like、OPC-like，其中两个状态包含进一步细分的程序。

AC-like 的代表性基因包括 GFAP、AQP4、SLC1A3 等。其生物学命名依赖与正常星形胶质细胞表达特征的比较，而非事先把已知 marker 作为唯一输入。原始 meta-module 为 39 个基因；完整基因表须查 Supplementary Table S2，并与 [CanSig 的 annotations 数据](https://zenodo.org/records/14755682) 核对实际采用的版本。当前没有完成逐基因版本核验。

这一参考程序来自聚类和差异表达算法，本身存在方法依赖。因此：
- gene-set overlap 衡量对已有基因集合的复现；
- score correlation 衡量参考程序和发现程序在细胞上的共同变化；
- factor usage recovery 衡量分解模型本身的活性估计；
- 独立数据、扰动和模拟真值提供不同层次的证据。

参考 signature 不是真实潜在生成机制；同一数据内复现也不等于独立生物学验证。CanSig 的精确匹配规则沿用项目已有 12-03 更正记录，本文不另行简化或改写。

### 1.3 为什么不直接分析全 TME？

原文没有对排除免疫和基质细胞给出专门的比较实验。以下是设计层面的推断：
- 恶性细胞有较强患者特异性遗传与表达变异，适合考察跨患者状态发现。
- 全 TME 的谱系差异容易主导分解；例如 CD3D/TRAC、COL1A1/DCN、C1QA/LST1 可能首先构成身份因子。有限 K 下，较弱功能程序可能合并或丢失。
- 免疫与基质细胞拥有自己的参考状态、注释粒度及共表达结构；功能程序不一定互斥。
- 限制输入谱系有助于控制问题，但不证明算法能够在不预分群时区分身份和功能。

不宜因此断言全 TME 分解更差：若目标是跨谱系活动程序，限制谱系反而可能丢失重要信息。现有项目已选择成纤维细胞作为真实 TME 区室之一；12-04 T/NK 工程预实验见 [pilot](../pilots/2026-12-04_TNK_engineering_pilot_zh.md)。全 TME 和其他谱系是待评审的扩展，而非本日志改变既定方案。

## 2. 澄清 cNMF、普通 NMF 与共识策略

| 研究或工具 | 实际方法 | 主要目标 |
|---|---|---|
| [Kotliar et al., eLife, 2019](https://doi.org/10.7554/eLife.43803) | cNMF：固定 K 下多次随机初始化、因子聚类和共识重拟合 | identity/activity programs |
| [Gavish et al., Nature, 2023](https://doi.org/10.1038/s41586-023-06130-4) | 每个肿瘤独立 NMF、多 K 稳健程序筛选、跨患者聚合 | 泛癌恶性和非恶性细胞 meta-programs |
| [Zheng et al., Science, 2021](https://pubmed.ncbi.nlm.nih.gov/34914499/) | 泛癌 T 细胞整合、聚类及状态注释 | T cell states；不是以 cNMF 为核心 |
| [Cheng et al., Cell, 2021](https://pubmed.ncbi.nlm.nih.gov/33545035/) | 泛癌髓系细胞图谱、亚群分析 | myeloid states；不是以 cNMF 为核心 |
| [Chapple et al., Genome Biology, 2024](https://doi.org/10.1186/s13059-024-03309-4) | automatic consensus NMF (acNMF) | 神经母细胞瘤及非恶性细胞 GEP、程序自动聚合 |
| [GeneNMF](https://github.com/carmonalab/GeneNMF) | RcppML 分解、多 K、跨样本 meta-programs | 多样本程序发现 |

Gavish 的跨 rank、跨样本聚合不等于 Kotliar 的固定 rank、跨 seed 共识。RcppML 主要提供底层矩阵分解实现；GeneNMF 与 cNMF 则包含上游及下游处理。比较时需区分 solver 与 pipeline。

cNMF 常见的合理解释包括：非凸优化的不稳定性、成熟的共识流程、可解释的 gene loadings/usage、较少的样本结构假设和可直接接入生物学下游分析。尚未统计各方法文献使用频次，因此不宣称 cNMF 在所有领域占主导。

## 3. 非 cNMF 方法的真实应用实例

| 模型/方法 | 原始研究 | 分析对象及作用 |
|---|---|---|
| LIGER/iNMF | [A multi-modal single-cell and spatial expression map of metastatic breast cancer biopsies across clinicopathological features, Nature Medicine, 2024](https://doi.org/10.1038/s41591-024-03215-z) | 转移性乳腺癌；分别从 scRNA-seq、snRNA-seq 恶性细胞发现表达程序，再在程序层面比较 |
| CoGAPS | [Transfer Learning Reveals Cancer-Associated Fibroblasts Are Associated with Epithelial–Mesenchymal Transition and Inflammation in Cancer Cells in Pancreatic Ductal Adenocarcinoma, Cancer Research, 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC11065624/) | PDAC 上皮细胞；识别 EMT/炎症相关程序，并通过 ProjectR 投影及 CAF 相关实验检验 |
| ARD-NMF / SignatureAnalyzer | [Single cell characterization of myeloma and its precursor conditions reveals transcriptional signatures of early tumorigenesis, Nature Communications, 2022](https://doi.org/10.1038/s41467-022-33944-z) | 浆细胞；通过自动相关性确定的 NMF 发现疾病进展和遗传亚型相关程序 |
| GMDF | [Tooley et al., Pan-cancer mapping of single CD8+ T cell profiles reveals a TCF1:CXCR6 axis regulating CD28 co-stimulation and anti-tumor immunity, Cell Reports Medicine, 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC11293343/) | 泛癌 CD8 TIL；共享与 context-specific 程序分离、实验验证 |
| scHPF | [De novo gene signature identification from single-cell RNA-seq with hierarchical Poisson factorization, Molecular Systems Biology, 2019](https://doi.org/10.15252/msb.20188557) | 胶质瘤及 TME；非负概率矩阵分解，发现空间偏好程序 |
| Consensus scHPF | [Consensus scHPF Identifies Cell Type-Specific Drug Responses in Glioma by Integrating Large-Scale scRNA-seq](https://pmc.ncbi.nlm.nih.gov/articles/PMC10723271/) | 胶质瘤药物扰动；跨患者程序与细胞类型特异性响应；引用时需复核正式发表版本 |
| GeneNMF / RcppML | [Single-Cell Transcriptomic Landscape Deciphers Intratumoral Heterogeneity and Subtypes of Acral and Mucosal Melanomas](https://pmc.ncbi.nlm.nih.gov/articles/PMC12163602/) | 黑色素瘤细胞；独立分解及跨样本程序聚合 |

### 3.1 iNMF：联合学习共享和特异性成分

以细胞 × 基因方向表示：

$$X_i \approx U_i(B+V_i)$$

$$\min_{U_i,B,V_i\geq0}\sum_i\left(\|X_i-U_i(B+V_i)\|_F^2+\lambda\|U_iV_i\|_F^2\right)$$

B 为共享基因载荷，V_i 为对应样本的特异性修正，U_i 为细胞 usage。共享及特异性项使用同一 usage 和 factor index，因此 V_i 并不是独立的另一套程序。lambda 越大，对特异性重构项的惩罚越强；不能据此保证真实生物学特异性一定被保留或去除。

转移性乳腺癌应用表明 iNMF 不仅能整合细胞 embedding，也可直接利用 gene loadings 进行程序发现。后续需逐项核对论文参数、输出矩阵及聚合细节。

### 3.2 CoGAPS：贝叶斯分解和程序迁移

CoGAPS 以贝叶斯模型和 MCMC 推断非负幅度及 pattern 矩阵，与确定性最小二乘 NMF 有不同的统计假设。PDAC 研究的价值在于将程序作为可迁移的表型，利用 ProjectR 在独立实验数据上验证，而非只展示降维图。

其他应用：
- [Triple negative breast cancer metastasis involves complex EMT dynamics and requires vimentin](https://pmc.ncbi.nlm.nih.gov/articles/PMC9801390/)。
- [Spatial profiling of human PDAC reveals molecular alterations associated with venous invasion](https://pmc.ncbi.nlm.nih.gov/articles/PMC13078180/)。
- [Neoadjuvant immunotherapy promotes the formation of mature tertiary lymphoid structures](https://pmc.ncbi.nlm.nih.gov/articles/PMC12424053/)。

以上补充案例的具体参数、数据模态和程序筛选规则仍须逐篇复核。

### 3.3 ARD-NMF：有效 rank 的推断

从较大初始 rank 开始，利用先验及相关性参数收缩冗余因子。有效 rank 的推断不等于保证恢复真实程序数量。可与 cNMF 的 stability/reconstruction trade-off、Gavish 的多 K 筛选和 acNMF 自动聚合对照。

### 3.4 GMDF：最重要的直接竞争先例

GMDF（Generalizable Matrix Decomposition Framework）在原文主要泛癌分析中使用 9 个数据集、33,161 个 CD8 TIL、132 位患者、7 种癌症。GEO 摘要另有扩展样本统计，引用应明确对应分析范围。

示意模型：

$$X_i\approx H_iW+\sum_j a_{ij}H_i^jA_j$$

W 为共享程序，A_j 为 context-specific 程序，a_ij 表示数据集与 context 的关联。与 iNMF 相比，关键区别是共享项和特异性项使用独立 usage；公式为概念化表达，具体目标函数及约束以 STAR Methods 为准。

作者在 Supplementary Figure S1A–S1D 中用模拟数据比较共享和特异性程序恢复，报告 GMDF 在其设定下优于 iNMF/LIGER 的解耦表现。论文还通过 TCF1/CXCR6/CD28 相关实验研究 T 细胞功能。

**对创新性的限制：** 共享与特异性因子分离已有方法与模拟比较；不能宣称本项目首次研究该问题。应复核其模拟生成机制、参数、分母、代码和评价标准，进一步研究部分共享、低信号、谱系混合、相关 usage、不同噪声模型、样本数量不平衡等条件下的表现。不能仅凭一个有利于 GMDF 的模拟条件推断普适优势。

### 3.5 scHPF：计数概率模型

$$X_{cg}\sim\mathrm{Poisson}\left(\sum_k\theta_{ck}\beta_{gk}\right)$$

通过层次 Gamma 先验推断非负因子，可直接使用原始计数。严格而言属于概率矩阵分解而非经典确定性 NMF。其 consensus 扩展也表明 consensus 并非 cNMF 独有。

## 4. 已有 benchmark：不能混淆评估目标

| 研究 | 评估重点 | 对本项目的限制/启发 |
|---|---|---|
| [Welch et al., Cell, 2019, LIGER](https://doi.org/10.1016/j.cell.2019.05.006) | alignment、agreement、细胞对应关系、稀有群体 | 已有整合评测；不等于直接评估 gene loading/usage 真值 |
| [Tran et al., Genome Biology, 2020](https://doi.org/10.1186/s13059-019-1850-9) | 批校正、生物学保留、效率 | 第三方整合比较 |
| [Luecken et al., Nature Methods, 2022, scIB](https://doi.org/10.1038/s41592-021-01336-8) | atlas-level batch correction 和 biological conservation | 细胞类型、轨迹等保留指标不等于 GEP 恢复 |
| [Gao et al., Nature Biotechnology, 2021, Online iNMF](https://doi.org/10.1038/s41587-021-00867-x) | 在线学习、整合质量、计算规模 | 大规模联合分解基线 |
| [Chapple et al., acNMF, 2024](https://doi.org/10.1186/s13059-024-03309-4) | 模拟身份/活动程序、rank 与程序恢复、全组织真实数据 | 全 TME identity/activity benchmark 已有先例 |
| [Tooley et al., GMDF, 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC11293343/) | 共享/特异性程序恢复，直接与 iNMF 对比 | 最直接的多样本竞争先例 |
| [CSI-GEP](https://pmc.ncbi.nlm.nih.gov/articles/PMC11770216/) | atlas-scale NMF、共识及计算效率；含 online iNMF 对比 | 大规模速度比较已有先例；不同 CPU/GPU 硬件结果不可直接视为 solver 同条件优势 |
| [rliger runCINMF 文档](https://welch-lab.github.io/liger/reference/runCINMF.html) | consensus iNMF | 需固定版本并复核实现，不应把共识联合分解作为未有先例的创新 |

acNMF 特别值得阅读 Figure 1、Supplementary Figure S1 和 benchmarking methods：模拟包含 13 个 identity programs 及 1 个共享 activity program，表明输入真实程序数量与适合提取程序的分解 rank 不一定相等。讨论中记录的 K=14 和 K=22 恢复数字、iNMF 配置及补充材料具体结果，须在正式引用前逐项核对，暂不据此做方法排名。

## 5. 项目方法分类：将四个维度拆开

| 维度 | 例子 | 主要问题 |
|---|---|---|
| Statistical model / objective | Frobenius、KL、CoGAPS、log1pNMF、ARD、Poisson | 噪声、数据尺度、统计假设 |
| Optimization | MU、HALS、ANLS、BPP、coordinate descent、MCMC | 收敛、计算效率、局部解 |
| Stability / aggregation | 单次、multi-seed、multi-K、subsampling、consensus | 因子置换、分裂、合并、稳定性 |
| Multi-sample structure | pooled、independent + aggregation、iNMF、GMDF、consensus iNMF | 共享、部分共享、样本特异性及上下文依赖 |

软件名称并非互斥的数学类别。建议保留现有方法注册表，后续评估扩充 GMDF、ARD-NMF、acNMF、consensus iNMF 的可行性；scHPF 已在项目规划中，不将其作为全新决定。尤其区分：
- solver-controlled comparison：统一数据、objective、rank、初始化及停止规则（仅限可兼容方法）；
- native-pipeline comparison：允许每种方法按其统计模型采用合适输入及推荐预处理，并报告差异；
- 多样本方法还应固定划分单位、样本权重、可使用的 context 信息，并避免让某方法借助未给其他方法的真值。

## 6. 候选扩展实验（未决定、未运行）

| 实验 | 真值/证据 | 主要评价 |
|---|---|---|
| 单谱系内状态 | GBM 文献程序、CD8/TNK 状态、CAF 程序 | loading specificity、usage、参考 score、独立复现 |
| 全 TME 身份与活动解耦 | 已知 identity/activity 模拟、真实 TME | 跨谱系功能恢复、身份泄漏、合并与分裂 |
| 多样本共享与特异性 | 已知全共享、部分共享、样本特异性程序 | 共享/特异性识别、错误共享、稀有程序召回 |
| 上下文依赖 | 癌种/治疗 context，技术效应与生物学效应独立或混杂 | 上下文定位、独立验证、不可识别场景 |
| lambda / rank sensitivity | 不同共享程度及 usage 相关性 | iNMF 特异性惩罚、程序分裂合并、有效 rank |
| 规模与组成 | 样本/谱系细胞数不平衡、不同规模 | 大样本支配、运行时间、峰值内存、失败率 |

模拟生成机制应覆盖与不同候选模型相符及不相符的情形，例如独立 usage 与共享 usage、Poisson/NB 计数、低秩加性和非理想重叠；避免用单一模型自身的生成假设定义全部 benchmark。

延续项目已有五级真值体系、负对照及匹配审计。若基础谱主导 raw loading 指标，应与此前关于 specificity 分数的待决设计统一；不要通过本日志私自改动冻结阈值或评估公式。

全谱系 IFN response 可能具有共同成分和谱系特异下游响应。因此不能把一个共享因子预设为唯一正确答案，应分别评估 shared core、context-specific deviation 以及 usage。若统计上不可识别，需要报告不可识别或等价解，而不是强行进行一对一生物学解释。

## 7. 后续核查优先级

- [ ] GMDF：Figure 1、Supplementary Figure S1、STAR Methods，下载实现并核对目标函数、模拟、共享/特异性定义、评价规则和许可。
- [ ] acNMF：Figure 1、补充模拟、iNMF 运行配置及实际恢复指标，区分 rank search 与 consensus。
- [ ] LIGER 应用：转移性乳腺癌 GEP 的输入、参数、共享/特异性权重及跨模态聚合。
- [ ] ARD-NMF：有效 rank、正则化、程序筛选与 GPU 依赖。
- [ ] CoGAPS / ProjectR：原始输入、投影、独立验证和先验。
- [ ] 核对 CanSig/Neftel 原始 signature 文件版本及训练/测试数据重叠；真实参考不能替代模拟真值。
- [ ] 调查 GMDF、acNMF 等是否适合当前统一接口、计算预算及现有真实数据计划；经项目评审后再决定是否加入正式实验。

## 8. 拟议研究问题与声明边界

> How do different nonnegative factorization assumptions and multi-sample modeling strategies affect the identifiability and recovery of shared, context-specific, and cross-lineage transcriptional programs in heterogeneous tumor ecosystems?

该表述为研究方向建议，而非已验证的创新声明。现有文献证明非 cNMF 方法在真实肿瘤数据中可用，并且部分关键评测已经存在；剩余价值应来自系统性的假设对照、可识别性边界、跨层级证据和可复现评估，而不是简单增加软件数量或宣布首次研究。

**记录边界：** 本次为文献与设计整理，尚未穷尽文献、验证全部补充材料、复现源代码或运行任何新计算。不据此宣称特定算法全局最优。上述新增任务及方法优先级均待项目负责人确认。
