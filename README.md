# NMF Benchmark: Discovering Reproducible Gene Programs Across Patients and Sources in Single-Cell Data

**English** | [中文](README_zh.md) · [Project log](log/README.md)

> Progress report · Updated 2026-12-04 · Xin Xiong
>
> **Current stage**: defining the research question and benchmark design. The benchmark has not been run yet, so nothing below is a performance result.
>
> **Latest (2026-12-14)**: [Stage report: CanSig data and perturbation data](STAGE_REPORT.md): method logic, parameter rules, scoring, results with figures, and the plan for the T/B atlas.
>
> **New (2026-12-04)**: [Engineering pilot: 12 NMF methods on tumour-infiltrating T/NK cells](pilots/2026-12-04_TNK_engineering_pilot.md). All methods now run end to end on real data; this checks the pipeline and compute cost, not method performance.

---

## 1. Background and scope

### 1.1 What NMF does

NMF factorizes a non-negative expression matrix $X$ (genes × cells) into two non-negative matrices:

$$X_{g \times n} \approx W_{g \times K}\, H_{K \times n}, \qquad W \ge 0,\; H \ge 0$$

- **$W$ (gene loadings / spectra)**: each column is a **gene program** (gene expression program / signature), i.e. a set of genes that vary together, with weights.
- **$H$ (usage / activity)**: how much each cell uses each of the K programs, on a continuous scale.
- Because the factors can only **add, never cancel**, NMF gives a parts-based decomposition: one cell can use several programs at once (e.g. a cell-type identity program + a cell-cycle program + an interferon-response program).

### 1.2 NMF is already widely used to discover cell states across samples and sources, including in the TME

Program discovery with NMF is **not** a new problem, and it is not limited to malignant cells. Studies relevant to this project:

| Study | What was done | How it is used here |
|---|---|---|
| Gavish et al., *Nature* 2023 (3CA) | NMF within each tumour, programs clustered into meta-programs across >1,000 tumours; the analysis was also extended to **six common non-malignant cell types**, and these programs were used to map cell–cell relationships in the TME | Reference for lineage-specific programs, and the S2 (per-sample + consensus) strategy |
| Chapple et al., *Genome Biol* 2024 (acNMF) | cNMF run on matrices containing **malignant, immune, stromal and endothelial cells together**; split-half replication and a reproducibility-based choice of K; 41 programs in the discovery dataset (32 cell types/states, 7 activity programs); compared with iNMF, scVI and SignatureAnalyzer on simulated data | **Closest prior work**: whole-TME factorization, rank selection, consensus, and a small method comparison |
| Kotliar et al. (TCAT/starCAT) | cNMF per dataset across several T-cell datasets, programs clustered across datasets | Reference T-cell programs; the S3 (per-source + consensus) strategy |
| Zheng et al., *Science* 2021 | Pan-cancer T-cell atlas: 316 donors, 21 cancer types; T-cell composition patterns and multiple exhaustion paths (not NMF-based) | External reference for T-cell states, independent of NMF |
| Cheng et al., *Cell* 2021 | Pan-cancer atlas of tumour-infiltrating myeloid cells, including TAM and DC states (not NMF-based) | External reference for myeloid states |
| Barkley et al., *Nat Genet* 2022 | Recurrent cancer-cell gene modules across 15 cancer types, linked to TME cell types | Reference for malignant modules |

NMF is used far less often for the second level, **multicellular modules**, and there it takes a different input matrix: EcoTyper (*Cell* 2021) first defines cell states within each lineage, then finds co-occurring state combinations across ~6,000 tumours ("ecotypes"); CoVarNet (*Nature* 2025) discovers cellular modules in scRNA-seq data and recovers them in spatial transcriptomics.

| | Level 1: gene programs / cell states (**this project**) | Level 2: multicellular modules (**later work**) |
|---|---|---|
| Input matrix | genes × cells expression | samples × cell-state abundance, or spatial neighbourhood composition |
| What NMF yields | gene programs (W) and their activity in cells (H) | combinations of cell states that co-occur across samples or in space |
| Examples | 3CA, cNMF/acNMF, TCAT, Barkley et al.; the cell-state step of EcoTyper | EcoTyper ecotypes, CoVarNet cellular modules |
| How common | Widely used, in malignant cells and across TME lineages | Fewer studies |

Level 2 takes Level 1 output as input, so if cell states are not reproducible across sources and samples, modules built on them will not be reliable either. This project focuses on **Level 1**.

### 1.3 What is still open

Each study above chose **one** pipeline and its own rules: whether to factorize per tumour, per dataset or on pooled cells; how to choose K; how to build a consensus; how to filter technical and source-specific programs. These choices are rarely compared head to head on the same data. acNMF comes closest, but its comparison uses simulated data and scores programs by hard cell labels; CanSig (Section 3) compares integration strategies but includes only one NMF method and only malignant cells.

So the contribution of this project is **not** to discover TME programs for the first time, but to **evaluate the methodological choices behind them** across sources and samples. The published programs and atlases above (3CA non-malignant meta-programs, TCAT, Zheng et al., Cheng et al.) serve as external references (Tier 1), so evaluation does not rely only on NMF-derived signatures.

### 1.4 Known issues of NMF that make these choices matter

1. **Non-unique solutions, sensitive to initialization**: different random seeds give different W, so a consensus is needed (cNMF builds one across seeds).
2. **K must be chosen**: programs split or merge as K changes.
3. **Loss function and input transformation**: Frobenius or KL/Poisson loss? Raw counts, log1p, or variance-normalized input? These choices change the programs that come out.
4. **Batch and patient effects**: when patients are pooled, patient-specific expression (e.g. CNV-driven expression) can be learned as a spurious "shared program".

---

## 2. Core question

> **When NMF is used to discover reproducible gene programs in single-cell data spanning many patients and sources, do the results depend mainly on the NMF model itself or on how samples are integrated? Under which data conditions does each combination fail?**

This breaks down into three measurable sub-questions:

- **Accuracy**: are known programs recovered? Are spurious shared programs produced (source-specific, technical or doublet programs)?
- **Reproducibility**: are programs stable across random seeds, values of K, patient subsampling and datasets?
- **Usability**: can programs be read out reliably at the patient level and linked to biological or clinical variables?

---

## 3. Related work: CanSig (Barkmann et al., *Cancer Research* 2026)

**CanSig Benchmarks Methods for Reproducible Cancer Cell State Discovery from Single-Cell Transcriptomic Data**
Barkmann F, Yates J, Czyż P, Kraft A, Glettig M, Beerenwinkel N, Boeva V. *Cancer Res* 2026; 86(4): 873–88. [doi:10.1158/0008-5472.CAN-25-0940](https://doi.org/10.1158/0008-5472.CAN-25-0940) · [Benchmark docs](https://boevalab.github.io/CanSig-benchmark) · [Code](https://github.com/BoevaLab/CanSig-benchmark)

> Figures in this section are reproduced without modification (cropped from the article page) from Barkmann et al., *Cancer Res* 2026, under the [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/) license. The captions are my own short summaries.

### 3.1 The question they ask

Signatures of shared transcriptional states in cancer cells are often hard to reproduce between studies, and it is unclear whether the discrepancies are biological or come from the analysis method. CanSig asks: **when malignant cells from many patients are analysed jointly, which integration strategy best finds shared states that are reproducible and clinically relevant?**

### 3.2 Design

- **Scale**: 13 methods, 12 scRNA-seq datasets, 5 cancer types (glioblastoma, breast cancer, lung adenocarcinoma, rhabdomyosarcoma, cutaneous squamous cell carcinoma), 185 patients, ~174,000 malignant cells. Data come from the Curated Cancer Cell Atlas (3CA).
- **Two families of strategy** (Fig. 1A):
  - *Early integration* (11 methods: BBKNN, CCA, Combat, Dhaka, fastMNN, Harmony, ldvae, MNC, rPCA, Scanorama, scVI): integrate all patients into a shared latent space, then Leiden clustering + differential expression (top 50 genes per cluster) to obtain signatures.
  - *Late integration* (GeneNMF, scalop): find programs within each patient, then aggregate them into meta-programs.
- **Two phases of evaluation**:
  1. *Integration quality* (Fig. 1B): scIB batch-correction and biological-conservation scores, total = 0.6 × bio-cons + 0.4 × batch-corr; cells labelled by their highest-scoring ground-truth signature.
  2. *Signature discovery* (Fig. 1C), run at k, k+1 and k+2 signatures (k = number of published states):
     - **rediscovery** of published states (e.g. Neftel's four glioblastoma states), using a new *gene expression signature score*: Spearman correlation across cells between each ground-truth signature score and its best-matching discovered signature, minus a penalty if the discovered signature also tracks other ground-truth signatures;
     - **cross-dataset reproducibility** in independent datasets of the same cancer type, plus "consistency" scores that treat each method's own signatures as ground truth (no dependence on published signatures);
     - **clinical relevance** in TCGA bulk data (survival, lymph node metastasis, therapy response);
     - **sample efficiency** (5–20 patients), **robustness to sparsity**, and **runtime/memory**.

![CanSig Figure 1](figures/cansig_fig1.png)

*Figure 1 (Barkmann et al. 2026). Overview of CanSig. **A**, early vs late integration and the methods tested. **B**, phase 1: integration quality with scIB metrics. **C**, phase 2: datasets used, and evaluation of discovered signatures by signature score, marker overlap, bulk scoring and survival.*

### 3.3 Main findings

**Signature rediscovery, sample size, sparsity and cost (Fig. 3)**

- BBKNN was the best method overall for rediscovering published states (mean rank 2.9), followed by **GeneNMF** and fastMNN.
- scalop did very well on the datasets it was developed on (Neftel Smart-seq2) but poorly elsewhere; no method rediscovered the breast cancer states of Wu et al.
- With 5–20 patients, BBKNN and fastMNN were already stable, while the late-integration methods (GeneNMF, scalop) improved as patients were added.
- Most methods tolerated realistic (expression-dependent) dropout; all degraded under uniform dropout. Late integration needed more memory and time.

![CanSig Figure 3](figures/cansig_fig3.png)

*Figure 3 (Barkmann et al. 2026). **A**, rediscovery score per method × dataset at k, k+1, k+2. **B–C**, per-signature scores (Neftel SS2, Ji). **D**, sample efficiency. **E**, simulated sparsity. **F**, runtime and memory.*

**Cross-dataset reproducibility (Fig. 4)**

- Rediscovering published states in external datasets was hard for every method; BBKNN and scVI did best, followed by scalop. A rare lung adenocarcinoma state (ts3) was not recovered by any method.
- When each method's own signatures were used as the reference, **GeneNMF and MNC were the most reproducible across datasets** of the same cancer type, but GeneNMF's signatures were among the least rediscoverable by *other* methods.

![CanSig Figure 4](figures/cansig_fig4.png)

*Figure 4 (Barkmann et al. 2026). **A–B**, rediscovery of published states in external glioblastoma and lung adenocarcinoma datasets. **C**, cross-method consistency. **D–E**, cross-dataset consistency of each method's own signatures.*

**Clinical relevance (Fig. 5)**

- In TCGA glioblastoma, the **GeneNMF** signatures were the most associated with survival (best average rank), with BBKNN second.
- In TCGA lung adenocarcinoma, BBKNN ranked first for survival and therapy response, fastMNN first for lymph node metastasis, and GeneNMF ranked last for survival.

![CanSig Figure 5](figures/cansig_fig5.png)

*Figure 5 (Barkmann et al. 2026). Association of discovered signatures with survival in TCGA glioblastoma (**A**) and lung adenocarcinoma (**B**), and with lymph node metastasis (**C**) and therapy response (**D**) in lung adenocarcinoma.*

**Overall recommendation**: Harmony, fastMNN, MNC and BBKNN were the most consistent; early integration suits small cohorts (roughly < 10 patients), while Harmony and late integration hold up better in larger cohorts.

### 3.4 What we borrow, and what it leaves open

The single NMF representative, GeneNMF, behaves very differently across tasks: near the top for rediscovery, cross-dataset consistency and glioblastoma survival, but last for lung adenocarcinoma survival and weak on cross-method consistency. CanSig cannot tell whether this comes from NMF itself, from GeneNMF's per-sample design, or from its settings. That is exactly what this project separates.

| CanSig | This project |
|---|---|
| Compares **integration strategies**; NMF is represented only by GeneNMF | Compares **NMF engine × integration strategy** |
| Outputs **discrete states**: each cell assigned to its highest-scoring state (the authors note this is a limitation, given plasticity of states) | Outputs **continuous, overlapping gene programs** |
| **Malignant cells only** | Extends to the **TME** (T/NK, myeloid, etc.) |
| **No simulations** (left for future work); ground truth is partly circular because some published states were found with benchmarked methods | Simulated and semi-synthetic data with known truth as Tier 0 |
| Robustness of signatures to resampling/subsampling **not assessed** (listed as a limitation) | Stability across seeds, K and patient subsampling is a core axis |
| Does not address K selection, initialization, loss function or input transformation | Treated as NMF-specific evaluation axes |

**Borrowed**: the two-phase, three-axis framework (rediscovery, reproducibility, clinical relevance); the gene expression signature score; the self-referenced consistency scores; the sample-size and sparsity experiments; evaluation at k, k+1, k+2; and CanSig's recommended pipelines (Harmony/BBKNN + Leiden + DE) as non-NMF baselines. Their datasets (via 3CA) and API can be reused directly.


---

## 4. Benchmark design

### 4.1 Two factors

```mermaid
flowchart LR
    D[Multi-patient / multi-source scRNA-seq] --> S{Integration strategy}
    S --> S1[S1 Pooled: one factorization]
    S --> S2[S2 Per-sample NMF + cross-sample consensus]
    S --> S3[S3 Per-source NMF + cross-source consensus]
    S --> S4[S4 Joint factorization: LIGER iNMF]
    S1 & S2 & S3 --> E{NMF engine}
    E --> E1[sklearn NMF]
    E --> E2[RcppML]
    E --> E3[cNMF]
    E --> E4[log1pNMF]
    E --> E5[CoGAPS]
    E1 & E2 & E3 & E4 & E5 & S4 --> P[Gene programs W]
    P --> M[Common evaluation]
```

**Factor A: NMF engine** (the model and implementation used for a single factorization)

| Engine | Notes |
|---|---|
| sklearn NMF | Frobenius / KL loss; baseline |
| RcppML | Fast, with regularization |
| cNMF | Consensus across **random seeds**; built-in K selection |
| log1pNMF | Likelihood suited to count data |
| CoGAPS | Bayesian NMF |

**Factor B: integration strategy** (how results from many samples are combined)

| Strategy | Procedure | Precedent |
|---|---|---|
| S1 Pooled | Factorize all cells of a lineage together (optionally on Harmony-corrected input) | Common practice |
| S2 Per-sample + consensus | Factorize each sample at K = 4–9 → keep programs reproduced across K → cluster across samples into meta-programs | Gavish et al. 2023 (3CA), GeneNMF |
| S3 Per-source + consensus | Factorize each dataset separately → cluster across datasets; programs seen in only one source are treated as source-specific | TCAT/starCAT |
| S4 Joint factorization | Shared W plus dataset-specific components | LIGER (iNMF) |

> Two different kinds of "consensus": cNMF's consensus is **across random seeds** and addresses initialization; the S2/S3 consensus is **across samples or sources** and separates shared from sample-specific programs. S2/S3 are wrappers that can be put around any engine.

**Comparators**: GeneNMF (an existing implementation of S2); CanSig's recommended Harmony/BBKNN + Leiden + DE (non-NMF baseline).

### 4.2 Held fixed for a fair comparison

- Same cells and same gene universe; the HVG selection scheme is tested separately as a secondary factor
- Same K grid; several random seeds per combination
- Same post-processing: top-50 genes per program, and shared rules for cross-K reproducibility and meta-program clustering
- All thresholds frozen before discovery; no tuning on downstream results

### 4.3 Three tiers of data

| Tier | Data | Ground truth | Question |
|---|---|---|---|
| **Tier 0: simulation** | Synthetic data with known truth: identity programs, continuous state programs, overlapping programs, rare programs, source-specific programs, technical (mitochondrial) programs | Fully known | Are programs recovered correctly? Are spurious shared programs produced? When does each combination fail? |
| **Tier 1: reference** | Malignant cells: Neftel glioblastoma and the CanSig datasets; TME lineages: 3CA non-malignant meta-programs, TCAT's 46 T-cell cGEPs, and the Zheng et al. (T cell) and Cheng et al. (myeloid) atlases | Established programs | Do conclusions carry over to real data? How do they compare with CanSig? |
| **Tier 2: application** | Pan-cancer TME data (T/NK first, then myeloid), with a held-out lockbox source | None | Do programs replicate across sources? Are they usable at the patient level? |

Because fully simulated scRNA-seq data can be unrealistic (one reason CanSig left simulations out), Tier 0 also includes semi-synthetic data: known programs spiked into real expression matrices.

The simulations vary the number of patients (5 / 10 / 20 / 40), cells per sample (100–1,000), batch strength, and program rarity and overlap.

### 4.4 Metrics

| Dimension | Metric | Tiers |
|---|---|---|
| Accuracy | Match of W and H to truth (cosine / Spearman); CanSig-style signature rediscovery score | 0, 1 |
| Spurious programs | Fraction of source-specific, technical or doublet programs called as shared | 0, 2 |
| Stability | Program agreement across seeds, K and patient subsampling | 0, 1, 2 |
| Reproducibility | Program match rate across datasets / to the lockbox source | 1, 2 |
| Usability | Patient-level split-half reliability (Spearman–Brown corrected); separation of identity and state programs | 2 |
| Cost | Runtime, peak memory | all |

### 4.5 Order of work

1. **Tier 0**: run the full factorial design on simulated data (5 engines × S1–S3, plus S4), prune combinations, and plot how the ranking of strategies changes with number of patients and batch strength.
2. **Tier 1**: keep 4–6 combinations and validate them on Neftel glioblastoma and TCAT-referenced T-cell data.
3. **Tier 2**: keep 2–3 combinations and apply them to pan-cancer TME data, opening the lockbox source last.

**Expected output**: not "method X is best", but guidance on which engine paired with which integration strategy to use under which data conditions.

---

## 5. Progress and next steps

**Done**
- Scope fixed: gene programs and cell states only
- Reviewed prior NMF program discovery in malignant cells and across the TME (3CA, acNMF, cNMF, TCAT, Barkley et al., EcoTyper, GeneNMF) and lineage atlases (Zheng et al., Cheng et al.), and how each defines a "reliable program". Shared principles: discover within an analysis unit, accept programs based on replication across units, and explicitly filter technical and doublet programs
- Reviewed CanSig and defined how this project differs from it
- The TME pilot already includes a simulator prototype with known ground truth and a per-source discovery pipeline; it passed synthetic validation (which only shows the code works as designed)
- **Engineering pilot on real data (2026-12-04)**: 12 NMF methods (scikit-learn ×3, cNMF, RcppML ×2, fastTopics, log1pNMF, CoGAPS, NMF brunet/nsNMF, LIGER iNMF) on T/NK cells from 4 tumour samples, run through one common interface. 154/154 runs finished, none failed, each under 1 GB of memory. Programs look sensible, and three issues to fix before the full run were found → [details](pilots/2026-12-04_TNK_engineering_pilot.md)

**Next (in order)**
1. Extend the simulator: overlapping and rare programs; parameters for number of patients and batch strength
2. Write a common interface for each engine (AnnData in; W and H out) and implement the S2/S3 consensus wrappers
3. Run a small pilot on Tier 0 to confirm the pipeline works end to end and estimate compute cost

**Questions for discussion**
1. Is the focus on gene programs and cell states the right scope?
2. Beyond S1–S4, should other integration approaches be added, e.g. NMF on non-negative Harmony-corrected expression?
3. For Tier 1 references: besides Neftel glioblastoma and TCAT, are there better TME datasets with established programs?
4. Is the comparison of count-likelihood models (log1pNMF, KL) with Frobenius loss worth pursuing as a separate line?

---

## References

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
