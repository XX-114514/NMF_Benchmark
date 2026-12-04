# Engineering pilot: 12 NMF methods on tumour-infiltrating T/NK cells

**English** | [中文](2026-12-04_TNK_engineering_pilot_zh.md) · [← Back to main page](../README.md)

> Run on 2026-12-04 · Xin Xiong
>
> **This is an engineering pilot, not a benchmark result.** Its only purposes are to check that every method runs end to end on real tumour data under one common interface, and to measure runtime, memory and failure rates so that the full benchmark can be sized. Four hand-picked samples and two values of K cannot support any ranking of methods or any biological conclusion.

---

## 1. Summary

- **All 154 planned runs finished, none failed.** The whole array completed about 6 minutes after submission on the WEHI cluster (one CPU core per run).
- **Every method stays under 1 GB of memory** on samples of 500–1,350 cells. The slowest method (CoGAPS) needs about 4–6 minutes per run, the fastest (RcppML, sklearn Frobenius) about 10 seconds.
- **The programs look biologically sensible.** Most methods recover the expected T/NK states (cytotoxic, regulatory T cell, naive/memory, exhaustion, proliferation, stress) in each sample.
- **Three things to fix before the full run** (§5): restrict every method to the same gene space before comparing programs; check that the random seed really changes the initialization in three methods; give the NMF-package methods (brunet, nsNMF) a larger iteration budget or report them as non-converged.

---

## 2. Data

**Cell population**: T and NK cells (major-lineage labels from our frozen pan-cancer annotation, strict-eligibility cells only), tumour tissue only.

**Samples**: four samples from the development split of the T/NK sample set, chosen by hand to cover four sources and four cancer types:

| Sample | Source | Cancer type | Cells | NK cells | Median UMI per cell |
|---|---|---|---:|---:|---:|
| TNK_0040 | GSE161529 | Breast cancer | 502 | 50 | 1,269 |
| TNK_0086 | GSE179994 | NSCLC | 766 | 90 | 2,239 |
| TNK_0057 | GSE166555 | Colorectal cancer | 1,031 | 62 | 2,016 |
| TNK_0158 | GSE201347 | Gastric cancer | 1,350 | 153 | 1,425 |

How the full sample set was built (one sample per patient, at most 8 patients per source, 300–2,000 cells per sample, development and held-out splits by source) is described in the main page. The held-out sources were not touched.

**Genes**: the 12,498 genes measured in all 53 sources of the integrated dataset; TCR variable genes are not among them. For each sample, 2,000 highly variable genes (HVGs) were selected by variance of log1p-CP10k expression. The CP10k denominator uses all 12,498 genes, and mitochondrial, ribosomal and sex-chromosome genes were not eligible as HVGs. **Every method received the same frozen HVG list for a given sample**, including cNMF, which otherwise selects its own HVGs.

---

## 3. Methods and design

| Method | Implementation | Input | Model |
|---|---|---|---|
| sklearn_fro | scikit-learn 1.9.1 | CP10k | Frobenius loss |
| sklearn_fro_varnorm | scikit-learn 1.9.1 | CP10k, genes scaled to unit variance (not centred) | Frobenius loss; control for gene scaling |
| sklearn_kl | scikit-learn 1.9.1 | CP10k | KL divergence |
| cNMF | cNMF 1.7.1 | raw counts | consensus over 20 factorizations |
| RcppML | RcppML 1.0.0 | CP10k | Frobenius loss, 2 restarts |
| RcppML_varnorm | RcppML 1.0.0 | CP10k, unit-variance genes | as above; control for gene scaling |
| fastTopics | fastTopics 0.7-38 | raw counts | Poisson NMF (topic model) |
| log1pNMF | log1pNMF 0.1-6 | raw counts | Poisson model with log1p link |
| CoGAPS | CoGAPS 3.33.2 | log1p-CP10k | Bayesian NMF |
| NMF_brunet | NMF 0.28 | CP10k | KL divergence (Brunet) |
| NMF_nsNMF | NMF 0.28 | CP10k | non-smooth NMF |
| LIGER_iNMF | RcppPlanc 2.0.16 | per-sample normalized, scaled (not centred) | integrative NMF, shared W + sample-specific V |

**Design**

- 11 per-sample methods × 4 samples × K ∈ {5, 8}.
- The 8 fast methods were run with seeds 1 and 2. brunet, nsNMF and CoGAPS were run with seed 1 only.
- LIGER_iNMF, which is a multi-sample method by design, was run once per K on the four samples pooled and grouped by sample. Genes: the 2,232 HVGs shared by at least two samples.
- 154 runs in total, one CPU core each, 50-minute time limit, 8 GB memory limit.
- All methods are called through one wrapper that returns W (genes × K) and H (K × cells), checks dimensions, non-negativity and cell/gene identifiers, and records package versions, convergence status, runtime and peak memory. Failures and non-converged runs count towards the planned total.

**Software environment**: each environment is packed into an Apptainer image (R 4.3.3, Python 3.11), built from exact package lists, so that the same versions can be used on any node.

---

## 4. Results

### 4.1 Did each method run, and at what cost?

| Method | Planned | OK | Not converged | Failed | Median time per run | Longest run | Peak memory |
|---|---:|---:|---:|---:|---:|---:|---:|
| sklearn_fro | 16 | 14 | 2 | 0 | 6 s | 12 s | 466 MB |
| sklearn_fro_varnorm | 16 | 15 | 1 | 0 | 7 s | 12 s | 465 MB |
| sklearn_kl | 16 | 16 | 0 | 0 | 21 s | 57 s | 465 MB |
| RcppML | 16 | 16 | 0 | 0 | 9 s | 11 s | 257 MB |
| RcppML_varnorm | 16 | 16 | 0 | 0 | 9 s | 11 s | 259 MB |
| cNMF | 16 | 16 | 0 | 0 | 36 s | 68 s | 684 MB |
| fastTopics | 16 | 16 | 0 | 0 | 53 s | 74 s | 363 MB |
| log1pNMF | 16 | 16 | 0 | 0 | 77 s | 117 s | 282 MB |
| CoGAPS | 8 | 8 | 0 | 0 | 220 s | 350 s | 808 MB |
| NMF_brunet | 8 | 2 | 6 | 0 | 101 s | 215 s | 659 MB |
| NMF_nsNMF | 8 | 1 | 7 | 0 | 120 s | 218 s | 651 MB |
| LIGER_iNMF (pooled) | 2 | 2 | 0 | 0 | 18 s | 19 s | 431 MB |

"Not converged" means the method reached its iteration limit (2,000 for brunet and nsNMF; 1,000 for sklearn) before meeting its tolerance. These runs still return a factorization and are kept, but are reported separately. For CoGAPS, cNMF, fastTopics, log1pNMF and LIGER the interface does not report a comparable convergence criterion.

### 4.2 Do the programs look sensible?

For each program, genes were ranked by a **specificity score**, log2(normalized loading ÷ mean loading across programs), within the sample's frozen HVG list. The top 30 genes were then compared with ten small marker sets for T/NK states. A program was labelled with a state if at least two of its top-30 genes belonged to that state's marker set.

**This labelling is a sanity check only.** The marker sets were written by hand, and the two-gene threshold is arbitrary.

Example: colorectal sample TNK_0057, fastTopics, K = 8 (top 12 genes by specificity):

| Program | Label | Top genes |
|---|---|---|
| 1 | Th17-like (CD4) | IL17A, CD40LG, CCL20, CCR6, KLRB1, FURIN, … |
| 2 | early activation / response (no marker-set label) | LMNA, ZNF331, TNFAIP3, CREM, RGCC, ODC1, FOSL2, ANXA1, … |
| 3 | cytotoxic / NK-like | GNLY, TYROBP, FGFBP2, KLRD1, GZMA, PRF1, HOPX, NKG7, … |
| 4 | regulatory T cell | FOXP3, IL2RA, IKZF2, TNFRSF4, CTLA4, LAYN, TIGIT, TNFRSF9, … |
| 5 | naive / memory | CCR7, KLF2, SELL, IL7R, PTGER2, ZFP36L2, … |
| 6 | stress / heat shock | HSPA1A, HSPA1B, DNAJB1, DNAJA4, BAG3, HSPB1, NR4A1, … |
| 7 | proliferation **+ epithelial genes** | PIGR, LGALS4, CKB, FXYD3, KRT8, PCNA, CENPF, TUBB, … |
| 8 | activated CD8 (GZMK⁺ IFNG⁺ HLA-DR⁺) | CCL4, GZMH, CD8A, GZMK, IFNG, LAG3, HLA-DRA, … |

Program 7 mixes proliferation genes with epithelial genes (PIGR, LGALS4, KRT8). In T cells this most likely reflects doublets or ambient RNA from tumour epithelium. This is exactly the kind of **technical program** the benchmark needs to detect and report separately, rather than count as a discovered cell state.

Average number of distinct states recovered per sample (seed 1) and fraction of programs with no state label:

| Method | States, K = 5 | States, K = 8 | Unlabelled, K = 5 | Unlabelled, K = 8 |
|---|---:|---:|---:|---:|
| fastTopics | 3.5 | 5.3 | 20% | 19% |
| LIGER_iNMF (pooled) | 4.0 | 5.0 | 0% | 25% |
| sklearn_kl | 3.8 | 4.8 | 10% | 34% |
| log1pNMF | 3.3 | 4.8 | 25% | 25% |
| NMF_nsNMF | 4.0 | 4.8 | 15% | 34% |
| NMF_brunet | 4.0 | 4.3 | 10% | 28% |
| RcppML | 3.5 | 4.3 | 20% | 28% |
| sklearn_fro | 3.5 | 4.0 | 15% | 34% |
| RcppML_varnorm | 3.3 | 4.0 | 30% | 44% |
| sklearn_fro_varnorm | 3.3 | 4.0 | 30% | 44% |
| cNMF | 3.3 | 3.8 | 35% | 44% |
| CoGAPS | 3.3 | 3.5 | 30% | 47% |

The differences in this table are small and rest on four samples, two K values and a crude labelling rule. **They should not be read as a ranking.** "Unlabelled" programs are not necessarily poor: program 2 above, for example, is a coherent activation program that simply has no matching marker set. No interferon-response program appeared in any of the four samples.

### 4.3 Stability across random seeds (fast methods)

Programs from seeds 1 and 2 were matched one-to-one by cosine similarity of W:

| Method | Median matched cosine | Lowest matched cosine |
|---|---:|---:|
| RcppML | 0.999 | 0.989 |
| RcppML_varnorm | 0.999 | 0.995 |
| fastTopics | 0.975 | 0.611 |
| log1pNMF | 0.967 | 0.824 |
| sklearn_kl | 0.955 | 0.609 |
| sklearn_fro, sklearn_fro_varnorm, cNMF | 1.000 | 1.000 |

The values of exactly 1.000 for the last three methods suggest that the seed did not change their initialization (for example, a deterministic SVD-based start). This has to be checked before their stability can be interpreted (§5).

---

## 5. Lessons and fixes before the full run

1. **Use one gene space when comparing programs.** cNMF reports loadings for all expressed genes (about 10,000), while the other methods report only the 2,000 input HVGs. In a first summary that did not restrict the gene space, cNMF appeared to produce mostly unlabelled programs. The cause was rare, lowly expressed genes dominating its specificity ranking. After restricting all methods to the same HVGs, cNMF looked like the others. All program comparisons in the benchmark will be made in a common, pre-specified gene space.
2. **Check seed handling.** For sklearn Frobenius and cNMF, confirm whether the seed changes the initialization; otherwise "seed stability" is trivially perfect.
3. **Convergence budgets.** brunet and nsNMF rarely converge within 2,000 iterations. Options: a larger budget, equal-runtime budgets across methods, or reporting them explicitly as non-converged.
4. **Technical programs.** Programs driven by doublets or ambient RNA (epithelial genes in T cells) appear even at K = 8. The benchmark needs an explicit, pre-specified rule to flag them.
5. **Compute is not a bottleneck.** At these sample sizes the full T/NK development set (133 samples) with K = 4–10 and several seeds is feasible within hours on the cluster.

## 6. Next steps

1. Fix seed handling and freeze the convergence budgets.
2. Run the full development set for T/NK, and the T-only, B/plasma and B-only variants.
3. Build cross-sample meta-programs with the same rules for every method (recurrence across samples, sources and cancer types), then test reproducibility on the held-out sources.
