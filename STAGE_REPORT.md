# NMF Benchmark Stage Report: CanSig Data and Perturbation Data (2026-11-22 to 2026-12-14)

**English** | [中文（简版）](STAGE_REPORT_zh.md) · [Home](README.md) · [Project log](log/README.md)

> **How to read each figure** (what every number means, how it is computed, how to interpret it): [figure guide, in Chinese](STAGE_REPORT_FIGURES_zh.md).

> Stage report · Status as of 2026-12-14 · Xin Xiong
>
> **Stage**: exploratory runs on real data. 21 NMF method variants (12 packages) were run with each package's **own default parameters** on the 10 CanSig malignant-cell datasets (3,638 runs) and on 22 external datasets (8,415 runs: 6 literature-signature + 16 perturbation scenarios). Three scoring schemes were designed and applied. The simulation layer of plan v2 (generator C, principle ablations) **has not started**, so all conclusions below come from real data with partial truth. None of this is a final benchmark result.
>
> **Focus of this report**: (1) the CanSig data, (2) the perturbation data, and for each the **logic of the methods, the parameter rules and the scoring**. The pan-cancer T/NK and B/plasma atlas is still being run; Section 9 gives the plan for it.
>
> **Where the numbers come from**: every scoring threshold and count (50 genes per program, 95th percentile of the null, reliability floor 0.5, sep ≥ 0.30, hypergeometric p < 0.01, …) was chosen by Claude and **has not been confirmed item by item**. The decisions that were made by the user are listed in Section 11.
>
> Detailed write-ups (in Chinese) are linked throughout. Two of them sit on **branches that are not yet merged**: `claude/stage-summary-20261213` (full rescoring after CoGAPS finished) and `claude/tb-atlas-truth-gene-space` (T/B atlas). Those links point to the branches directly.

---

## 1. Summary

### 1.1 What has been run

| Work stream | Data | Runs | Status |
|---|---|---|---|
| A. CanSig data (malignant cells) | 10 datasets, 5 truth-signature sets → 16 *truth set × dataset* combinations | 21 variants, 3,638 runs | **Done** (CoGAPS finished 12-13) |
| B. External data (`ext_pilot`) | 6 literature-signature + 16 perturbation scenarios | 8,415 runs | **Done** (Tirosh rerun on a fixed input finished 12-14). CoGAPS not run here |
| C. Perturbation scoring | 6–11 perturbation scenarios from B | three schemes: g01 (design truth), g02/g03 (held-out detection), g04/g05 (known programs; 4,331 runs scored) | **Done** (recomputed 12-12 after the missing K = 2 runs were added) |
| D. Pan-cancer T/NK + B/plasma atlas | 711,683 + 220,115 cells, 37 sources | 4 scenarios × 322 runs | Main scenario 316/322; three new scenarios running — **plan only in this report** |

### 1.2 Main findings so far

1. **On the CanSig data, the two scores rank methods almost the same way.** The new score (within-patient correlation minus an expression-matched null) and CanSig's own score agree at Spearman ρ = 0.93 across methods. CanSig's integration + clustering methods (BBKNN, scalop, scVI) still lead every NMF. Among NMFs, GeneNMF (per-sample NMF + meta-programs) is first (Fig. 1).
2. **Datasets differ far more than methods** (Ji, Neftel 0.22–0.44 vs Wu 0.07–0.14, Fig. 2). Scores still rise with K after the null is subtracted (Fig. 3).
3. **Parameters matter less than feared, inputs and read-outs matter more.** Raising iteration caps changes nothing. Seed consensus adds 0.03–0.10 (Fig. 5). How the top-50 genes are read off W reorders the middle of the ranking (Fig. 4).
4. **CoGAPS at its full default (50,000 iterations, median ~41 h per run) ranks 17th of 21.** Its low score is not caused by too few iterations.
5. **On perturbation data, the CanSig ranking predicts almost nothing** (ρ = 0.03 for g01 and −0.42 for g02, Fig. 6). Which perturbation it is explains 81% of the variance in detection, K 4%, and the method **0.4%** (Fig. 7). NMF as a whole is no better than PCA at finding perturbations.
6. **Only two patterns hold across every score.** (a) Unweighted Frobenius NMF (sklearn_fro, RcppML) is poor at small K: 0.16–0.19 known-program detection at K 2–4 vs 0.54–0.58 for cNMF, scHPF and variance-scaled Frobenius (Fig. 8). (b) Per-sample decomposition + merging (GeneNMF) is best on multi-cell-line data: 0.63 vs 0.25–0.37 for the plain NMFs (Fig. 9).
7. **log1pNMF is the method on which the two kinds of data disagree most.** It is last on CanSig, but near the top for following perturbation design (g01). It separates treated cells, but its gene signatures are not specific.

---

## 2. Research question and where this stage sits

[Plan v2](log/2026-12-03_project_plan_v2_zh.md) (2026-12-03) frames the project as an *assumption-aware* evaluation, not a software ranking:

> How do the mathematical assumptions of NMF-type methods (loss, gene weighting, regularisation, link function, consensus, multi-sample structure, K) change the **identifiability, failure modes, reproducibility and downstream clinical conclusions** of gene expression programs, and under which data conditions?

Evidence is organised by truth level:

| Level | Content | Status at this stage |
|---|---|---|
| G1 simulation | generator C: copy number, six program types, model-matched / mis-specified | **not started** (only the November generator-A prototype and the E3 negative control) |
| G2 semi-synthetic | real background + planted programs | not done; for the T/B atlas the user decided on 12-14 **not** to plant programs |
| G3 perturbation | sci-Plex, Cook EMT, Adamson, MIX-Seq, Jiang 2025, Frangieh 2021 | **run and scored** (Sections 7–8) |
| G4 literature | CanSig datasets with published state signatures; other 3CA datasets | CanSig scored (Section 6); 6 extra literature scenarios run, **not scored** |
| G5 no truth | seeds, K, cross-dataset | seed consistency + consensus done; T/B dev → held-out pending |

The order of work differs from plan v2 (P0 → P9). Since 12-04 the user asked to advance on the CanSig malignant-cell data first, then added perturbation data (12-08/09). So all methods were first run on real data and the scoring was then rebuilt around what those runs revealed.

```mermaid
flowchart LR
    P[Plan v2<br/>12-03] --> R1[CanSig round 1<br/>12-05 · VOIDED]
    R1 -->|wrong parameters| R2[CanSig round 2<br/>package defaults · 12-07]
    R2 --> SC[CanSig score audit<br/>new score v1.3 · 12-08]
    R2 --> DL[External truth data<br/>110 files, 34.7 GB · 12-08]
    DL --> EXT[ext_pilot runs<br/>22 scenarios · 12-08→12-14]
    EXT --> G01[g01 design truth]
    EXT --> G02[g02/g03 held-out detection]
    EXT --> G04[g04/g05 known programs]
    SC --> SUM[Stage summary 12-13<br/>CoGAPS complete]
    G01 & G02 & G04 --> SUM
    R2 -.same methods.-> TB[T/B atlas<br/>plan, Section 9]
```

---

## 3. Data

### 3.1 CanSig data (literature truth, G4)

The 10 malignant-cell datasets from CanSig (Barkmann et al., *Cancer Res* 2026), with their published state signatures as truth. Preprocessing follows CanSig exactly: G1-phase malignant cells, samples with > 50 G1 cells, and the same 4,000 HVGs for every method.

| Truth set | Datasets | Cancer | Origin of the truth signatures |
|---|---|---|---|
| ji_3 | Ji | cutaneous SCC | derived with CCA |
| kim_3 | Kim, Bischoff, Laughney | lung adenocarcinoma | derived with Monocle2 |
| neftel_4, neftel_6 | Neftel SS2, Neftel 10x, Couturier, Wang, Yuan | glioblastoma | derived with scalop |
| wu_4, wu_6 | Wu | breast | scalop variant |

The truth signatures were themselves produced by some of the methods being compared. That makes part of the comparison **circular** (see Section 10).

### 3.2 Perturbation data (design truth, G3)

All 16 perturbation scenarios use the same rules: min 200 genes per cell, stratified cap of 10,000 cells, all cell-cycle phases, 4,000 HVGs. Truth columns `cond_*` are never seen by the methods.

| Scenario | Design | Truth used | Single / multi-sample |
|---|---|---|---|
| sciplex2_a549 | drugs × doses, A549 | dose; p53 / Hallmark | single |
| cook_{a549, du145, mcf7, ovca420} | TGFβ / EGF / TNF time courses (0 d → 7 d) | time; EMT / pathway | single |
| adamson_upr | CRISPRi of the three UPR branches | knock-down 0/1; UPR | single |
| frangieh_ifng | melanoma line 2686, control vs IFNγ 1 ng/ml 16 h, 744-guide CRISPR library | IFNγ on / off; IFN pathway KO cells should stay off | single |
| mixseq_pool24 | 24 cell lines pooled, drug vs control | treatment, within cell line | **multi** |
| jiang_{ifng, ifnb, tnfa, tgfb, ins} | pathway Perturb-seq, 6 cell lines, ligand stimulation | non-targeting vs regulator KO | **multi** |
| sciplex4_*, norman2019 | run but not used in the scores yet | — | — |

Frangieh needed care. Its condition is fully confounded with the 10x channel, and the IFNγ arm has lower depth (median UMI 8,743 vs 12,450). The scPerturb `perturbation` column mislabels multi-guide cells, so targets are parsed from `guide_id` and only cells with exactly one guide are used.

---

## 4. How the methods differ: the logic

Every method approximates a non-negative matrix as **X ≈ W H**: W (genes × K) holds the gene loadings of K programs, H (K × cells) holds each cell's usage. The methods differ in three places: **what X is** (input transform), **what "≈" means** (loss / likelihood), and **what extra structure is imposed** (consensus, priors, multi-sample terms).

```mermaid
flowchart TB
    C[Raw counts, G1 malignant cells × 4,000 HVG] --> T1[CP10k]
    C --> T2[CP10k ÷ gene SD]
    C --> T3[log1p CP10k]
    C --> T4[raw counts]
    C --> T5[per-sample input]
    T1 -->|Frobenius| F1[sklearn_fro · RcppML]
    T1 -->|KL| F2[sklearn_kl · NMF brunet · nsNMF]
    T2 -->|Frobenius| F3[sklearn_fro_varnorm · cNMF consensus]
    T3 -->|Bayesian, MCMC| F4[CoGAPS]
    T3 -->|prior gene graph| F5[Spectra]
    T4 -->|Poisson| F6[fastTopics · scHPF]
    T4 -->|Poisson on log1p scale| F7[log1pNMF]
    T5 -->|shared W + sample-specific V| F8[LIGER iNMF]
    T5 -->|NMF per sample → cluster programs| F9[GeneNMF meta-programs]
    F1 & F2 & F3 & F4 & F5 & F6 & F7 & F8 & F9 --> O[W, H  →  top-50 gene signature per program]
```

### 4.1 Model of each variant

| Method (version) | Input | Model / objective | Solver |
|---|---|---|---|
| sklearn_fro (1.9.1) | CP10k | min ½‖X − WH‖²_F | coordinate descent |
| sklearn_kl | CP10k | min D_KL(X ‖ WH) | multiplicative updates |
| sklearn_fro_varnorm | CP10k, each gene ÷ SD (not centred) | Frobenius | coordinate descent |
| cNMF (1.7.1) | normalised, variance-scaled | Frobenius; 100 replicate factorisations pooled, density outliers removed (threshold 0.5), K-means into K clusters, median = consensus W, H by NNLS | via sklearn |
| RcppML (1.0.0) | CP10k | X ≈ W diag(d) H, L1-normalised factors, Frobenius | alternating NNLS |
| NMF_brunet (NMF 0.28) | CP10k | KL divergence | Brunet 2004 multiplicative updates |
| NMF_nsNMF | CP10k | X ≈ W S H, S = (1 − θ)I + (θ/K)11ᵀ, θ = 0.5; KL. S smooths H so W becomes sparser | multiplicative updates |
| fastTopics (0.7.38) | raw counts | Poisson NMF, x ~ Poisson((WH)) ≡ KL; convertible to a topic model | topicscore init, 100 EM + 100 SCD |
| log1pNMF (0.1.6) | raw counts | x ~ Poisson(λ), log(1 + λ/cc) = (LF), cc = 1: non-negative factors on the log1p scale, likelihood on counts | rank-1 init |
| scHPF (0.5.0) | raw counts | hierarchical Poisson factorisation with Gamma priors on cell and gene capacities | coordinate-ascent VI |
| LIGER_iNMF (RcppPlanc 2.0.16) | per sample, normalised + scaled | min Σ_s ‖E_s − (W + V_s)H_s‖²_F + λ Σ_s ‖V_s H_s‖²_F, λ = 5 | alternating NNLS |
| GeneNMF (0.4.0) | per sample | RcppML NMF inside each sample, then hierarchical clustering of programs by Jaccard similarity of top genes into meta-programs; **no global W or H** | — |
| Spectra (0.2.1) | log1p CP10k | semi-supervised factorisation; part of the gene factors is tied to a prior gene graph (**MSigDB Hallmark**, frozen) | gradient descent |
| CoGAPS (3.33.2) | log1p CP10k | Bayesian NMF with atomic (sparse point-mass) priors | Gibbs sampling, 50,000 iterations |

**The main divide is the loss.** Frobenius loss weights genes by their absolute scale, so at small K highly expressed genes and library size dominate the programs. KL / Poisson loss roughly weights each gene by its mean. This is why scaling genes (varnorm, cNMF, LIGER) moves Frobenius methods up.

### 4.2 From W to a gene signature

Every scoring scheme uses a 50-gene signature per program, read from W in one of two ways (W̃ = W with columns normalised to sum 1):

- **specificity** (main view): spec_gk = log₂[(W̃_gk + ε) / (mean_k′ W̃_gk′ + ε)], take the top 50. These are genes that are much higher in this program than in the others, so generic high-abundance genes cannot fill every program.
- **raw loading**: take the top 50 of W̃_gk.

GeneNMF has no W and uses its own meta-program genes. Fig. 4 shows that this choice is **not neutral**.

---

## 5. Parameters: rules, deviations and what went wrong

### 5.1 Rules (user decision 12-07)

Round 1 (12-04/05) reused shortened settings from the T/NK engineering pilot. For example, CoGAPS ran 2,000 iterations against a default of 50,000, and cNMF ran 20 replicates against a default of 100. In 6 of 12 packages the settings differed from the defaults. **Round 1 was voided and rerun from scratch.** Since then:

1. **Use each package's own defaults**, read from the *installed* version (function signatures, `CogapsParams` initialisers, CLI defaults), never from memory.
2. **Iteration caps may be raised, never lowered.** Each package keeps a pure-default variant (`_default`) that answers "what does a user get by calling it plainly".
3. Methods with deterministic default initialisation get a random-init variant (`_randinit`) for multi-seed analysis.
4. All methods share **the same input and the same K**. Package defaults such as "choose your own HVGs" or "choose your own K" are therefore not used.

### 5.2 Default vs round 1 vs used

Full table: [参数对照表](log/2026-12-07_cansig_round2_default_params/code/docs/参数对照表.md).

| Package | Parameter | Package default | Round 1 (voided) | Used now |
|---|---|---|---|---|
| CoGAPS | nIterations | 50000 | **2000** | 50000 |
| cNMF | n_iter (replicates) | 100 | **20** | 100 |
| | density_threshold | 0.5 | 0.5 | 0.5 (0.1 kept as a side output) |
| scikit-learn | max_iter | 200 | **1000** | 20000; `_default` 200 |
| | init | nndsvda | random | random; `_default` nndsvda |
| RcppML | tol / maxit / starts | 1e-4 / 100 / 1 | **1e-5 / 1000 / best of 2** | 1e-4 / 5000 / 1 |
| NMF brunet, nsNMF | maxIter | 2000 | 2000 | 10000 (61% / 82% of runs hit 2000) |
| fastTopics | procedure / init | 100 EM + 100 SCD / topicscore | **200 SCD / random** | default; `_randinit` random |
| log1pNMF | maxiter / init | 100 / rank1 | **200 / random** | 100; `_long` 1000; `_randinit` random |
| LIGER iNMF | lambda / niter | 5 / 30 | 5 / 30 | 5 / 30 |
| GeneNMF | k, nfeatures, max.exp / max.genes, min.confidence | 5:6, 2000, 3 / 200, 0.2 | CanSig's 3:12, 8000, 1e5 / 50, 0 | **both**: `GeneNMF` = CanSig's settings, `GeneNMF_default` = package defaults |
| scHPF | ntrials, max_iter, epsilon, a, c | 5, 1000, 0.001, 0.3, 0.3 | — | default |
| Spectra | lam, delta, rho, num_epochs | 0.01, 0.001, 0.001, 10000 | — | default; `use_cell_types = False` (only one cell type) |

### 5.3 Convergence and what it means for the results

- At the 10,000 cap, 18/70 nsNMF runs still had not met the default stopping rule. log1pNMF never meets its strict rule within 100 iterations. About half of the fastTopics runs end with a KKT residual > 0.01.
- **The longer-iteration controls do not change the scores** (log1pNMF_long vs log1pNMF in Fig. 1: 0.16 vs 0.17). Non-convergence is real but does not explain the rankings.
- CoGAPS cannot checkpoint in this build, so each run (1–4 days) has to finish in one Slurm job.

### 5.4 Input problems found along the way

| Problem | Effect | Fix |
|---|---|---|
| Tirosh oligodendroglioma: HVGs chosen on all cycle phases, but NMF gets only G1 cells, so **SPC24 is all-zero** in the input | 77 runs of NMF brunet / nsNMF / log1pNMF failed (they reject all-zero rows) | user chose option A (12-13): drop all-zero genes (3,999 genes) and rerun **all** methods on Tirosh (396 runs, done 12-14) |
| 359 K = 2 runs never submitted (Slurm queue cap) | K = 2 missing from perturbation scores | resubmitted 12-12, all scores recomputed |
| A partial cNMF work directory left from an earlier failure (node `/tmp` full) | wrapper refused to overwrite | directory removed, rerun |
| Editing a script while Slurm array tasks still read it | broken task | rule: never edit `methods/` or task tables during a run |

---

## 6. Scoring logic

### 6.1 Why CanSig's score needed changing for NMF

CanSig scores a method like this: take each program's top-50 genes, score every cell with `score_genes`, correlate with each truth signature's cell score **pooled over all patients**, penalise programs that also match other truths, and match greedily one-to-one. Auditing it on our runs ([analysis](log/2026-12-08_cansig_scoring_analysis/01_CanSig评分方法分析.md)) found four mismatches with NMF:

| # | Issue | Evidence |
|---|---|---|
| 1 | Pooling patients counts *between-patient* differences as recovered states | Wu: pooled 0.35 → within-patient 0.15, random gene sets 0.09. Patient η² of the truth scores: Wu 0.53–0.74, Kim ts1 0.86 |
| 2 | No null, and the null rises with K | 12 random 50-gene sets score 0.39 on Ji; real methods score 0.52 at K = 3 |
| 3 | Only top-50 genes, with no rule for picking them; W weights and H discarded | correlation of a program's H with its own top-50 score ranges 0.45–0.79 by method |
| 4 | Truths treated as independent, discrete states | Neftel npc1–npc2 correlate 0.78 (pooled), so a merge counts as a miss |

### 6.2 The new score (v1.3)

```mermaid
flowchart LR
    W[W, H of one run] --> S50[top-50 genes<br/>specificity]
    S50 --> SC[score_genes per cell]
    TR[truth signatures] --> TS[score_genes per cell]
    TS --> SCR{truth screening<br/>patient η² ≤ 0.5<br/>≥ 20 genes<br/>split-half reliability ≥ 0.5}
    SC --> R[within-patient Spearman,<br/>patients equally weighted]
    SCR --> R
    R --> M[Hungarian 1:1 matching<br/>S = mean matched r]
    NULL[2,000 expression-matched<br/>random 50-gene sets] --> MU[μ₀ K, per K]
    M --> ADJ["S_adj = (S − μ₀) / (1 − μ₀)"]
    MU --> ADJ
    M --> CAT[failure categories:<br/>recovered / split / merged /<br/>redundant / weak / missed]
```

- **Within-patient correlation.** r_s = Spearman inside patient s (≥ 50 cells), R = mean over patients. This removes credit for separating patients.
- **Calibration.** S_adj = (S − μ₀)/(1 − μ₀), so random = 0 and perfect = 1, like an adjusted Rand index. μ₀(K) is the mean score of K random programs, resampled 1,000 times.
- **Two baselines**, both reported (user decision 12-08): expression-matched random sets, and the same after removing a "generic axis" (the mean of 2,000 random signatures, regressed out within each patient).
- **Evaluable truths.** 19 of 26 truths pass the screening; 3 of the excluded ones sit near the 0.5 reliability floor (0.44–0.48). Ranking on evaluable truths vs on all truths: ρ = 0.98.

### 6.3 The three perturbation scores

| Score | Question | Truth | Read-out | Key choices |
|---|---|---|---|---|
| **g01** | Does a program follow the design? | dose (sci-Plex), time (Cook), KD 0/1 (Adamson), each within its relevant cell subset | \|ρ(design, H_k)\|, matched and calibrated as in 6.2 | null = random gene sets (not expression-matched: there are no truth genes) |
| **g02** | Can a program separate perturbed cells on *held-out* cells? | same design labels, 11 scenarios | **r_cv**: pick the best program on half A, read its correlation on half B (both orders, 4 splits). No null needed: the extra programs available at large K cannot inflate a held-out read-out | ceiling = a 50-up/50-down gene score built on A and read on B, without NMF; PCA with K components as reference |
| **g04** | Is the *known* program found, both in cells and in genes? | 66 known programs = pathway (IFNγ, IFNβ, TNFα, TGFβ, p53, UPR) × on/off contrast; gene sets from **three sources**: MSigDB Hallmark (db), the experiment's own top-50 DE genes (de), Jiang 2025 author lists (jiang) | detected = cell hit (r_best ≥ 95th pct of K random programs) **and** gene hit (hypergeometric p < 0.01 for top-50 overlap). Detection probability = share of runs (K × seeds) that detect it | evaluable only if the known-program score itself separates on/off (sep ≥ 0.30) |

The full definitions are in [数学逻辑](log/2026-12-09_known_program_eval/02_数学逻辑.md).

---

## 7. Results on the CanSig data

All panels use Δk = K − (number of published states) ∈ {0, 1, 2}, the seed median, and the mean over the 16 combinations.

![Fig. 1](figures/stage_report/fig1_cansig_method_scores.png)

*Fig. 1. Method scores on the CanSig data. Left: new score (S_adj, generic axis removed). Right: CanSig's score (specificity-ranked genes). Colour = method family. The two rankings agree (ρ = 0.93); the new score spreads the methods more and pulls the NMFs further below the CanSig integration methods.*

- **CanSig's own pipelines still lead**: BBKNN 0.51, scalop 0.49, scVI 0.47. Our rerun of GeneNMF (0.37) reproduces CanSig's stored GeneNMF (0.39).
- **The best plain NMFs are nsNMF and LIGER (0.32), then variance-scaled Frobenius (0.30).** cNMF and the KL variants come next (0.28–0.29).
- **CoGAPS ranks 17th of 21 (0.23)** after full sampling. Its truth "missed" share is 0.31, against 0.14–0.30 for most plain NMFs.
- **Spectra (0.22) and the three log1pNMF variants (0.16–0.17) are last.** A plausible reason for Spectra is that its Hallmark prior pulls programs toward pathways rather than the published states (not tested).

![Fig. 2](figures/stage_report/fig2_cansig_heatmap.png)

*Fig. 2. S_adj per method × combination. The column effect (dataset) dominates: Ji and Neftel score 0.22–0.44, Kim 0.15–0.23, Wu 0.07–0.14. CanSig also reported that no method recovers Wu's states. Here the reason is visible: Wu's truth scores are mostly patient identity (η² 0.53–0.74).*

![Fig. 3](figures/stage_report/fig3_cansig_delta_k.png)

*Fig. 3. Mean score over all methods against Δk. The random-gene-set null μ₀ rises with K, which is why raw scores at different K cannot be compared. S_adj also keeps rising up to Δk ≈ 7, so "more programs → better match" is not only a null effect. The two ends mix different truth sets (Δk = −4 only 6-state sets, Δk = 9 only 3-state sets); only the middle uses all 16 combinations. The reported window is Δk 0–2.*

![Fig. 4](figures/stage_report/fig4_cansig_gene_extraction.png)

*Fig. 4. CanSig score with top-50 genes ranked by specificity (blue) vs by raw loading (orange). Methods whose input is gene-scaled or on a log scale (LIGER, varnorm, log1pNMF, CoGAPS) do better with raw loadings: their W is already "specific". CP10k + Frobenius/KL methods do better with specificity. nsNMF collapses with raw loadings (0.52 → 0.34). **Comparing methods with only one read-out favours the methods that suit it.** That is why the report keeps specificity as the main view and shows the other alongside.*

![Fig. 5](figures/stage_report/fig5_cansig_consensus.png)

*Fig. 5. A single run (seed median) vs consensus across seeds, on the new score. Consensus helps most methods by 0.03–0.10. On CanSig's score the gain is almost 0.*

Exploratory experiment x01 tested whether per-patient processing is the reason GeneNMF scores high, by comparing per-patient metaprograms with pooled factorisation. **The hypothesis was not supported** ([x01](log/2026-12-08_cansig_scoring_analysis/07_x01_逐患者元程序验证.md)).

---

## 8. Results on the perturbation data

### 8.1 Does the CanSig ranking carry over?

![Fig. 6](figures/stage_report/fig6_perturb_vs_cansig.png)

*Fig. 6. Each method's score on the CanSig data (x, new score on evaluable truths) against its score on perturbation data (y), for the 15 plain variants scored everywhere. Left: g01, programs following dose / time / knock-down, ρ = 0.03. Right: g02, held-out detection at K 8–12, ρ = −0.42, with the dashed line at the PCA reference.*

- **g01**: log1pNMF moves from last on CanSig to near the top; unweighted Frobenius (sklearn_fro, RcppML) and Spectra are at the bottom. The gaps are concentrated at small K, and the typical failure is **merging** (several treatments land on one program). Across 6 scenarios ρ with the CanSig ranking lies between −0.23 and 0.21 depending on baseline and K window.
- **g02**: the ranking is unstable. The correlation swings with which methods are included: dropping log1pNMF gives 0.30 / −0.19 for small / large K, and grouping by package gives 0.17 / −0.03. The CanSig top-5 and bottom-5 differ by only −0.015 to +0.032 in detection. An earlier claim that the CanSig rank predicts **gene-level** overlap (0.52–0.54) was **withdrawn on 12-11**: it was driven by log1pNMF and Spectra alone.

![Fig. 7](figures/stage_report/fig7_perturb_variance.png)

*Fig. 7. Variance decomposition of held-out detection r_cv (g02). Which perturbation it is explains 81%, K 4% and the method 0.4%. Even after removing truth × K, the method explains only 4% of the remainder. Across all methods NMF averages r_cv 0.39 against 0.41 for PCA (detectable truths, K 8–12).*

### 8.2 Known-program detection (g04/g05)

![Fig. 8](figures/stage_report/fig8_known_program_single.png)

*Fig. 8. Probability of detecting a known program (cell hit and gene hit) in single-sample scenarios, by K band, averaged over the three truth sources. At K 2–4 unweighted Frobenius (sklearn_fro 0.19, RcppML 0.16) misses most programs, while cNMF (0.58), scHPF (0.56) and variance-scaled Frobenius (0.54) find them. By K 9–12 most methods reach 0.70–0.88. Spectra is the lowest from K 5 up.*

![Fig. 9](figures/stage_report/fig9_known_program_multi.png)

*Fig. 9. Multi-sample scenarios (MIX-Seq: 24 cell lines; Jiang 2025: 6 cell lines × 5 pathways). GeneNMF leads (0.63). Spectra's 0.55 is partly circular: its Hallmark prior contains the IFN, TNF and TGFβ pathways being tested. The plain NMFs sit at 0.25–0.37.*

- **The three truth sources agree**: in single-sample scenarios the method rankings under db, de and jiang correlate at r_best 0.92–0.97.
- **Frangieh IFNγ**: every method except unweighted Frobenius finds the IFN program at every K. sklearn_fro needs K ≥ 7, and RcppML at K = 6 finds it in only 1 of 3 seeds. The program found is indeed off in stimulated cells whose IFN pathway (IFNGR1/2, JAK1/2, STAT1) is knocked out.
- **Programs switched off in only a small fraction of cells are almost never found.** In Jiang IFN, about 90% of cells have the program on.
- The known-program ranking correlates with the CanSig new-score ranking at only 0.41, and with g02 at 0.65.

### 8.3 Reading the CanSig and perturbation results together

| | CanSig data | Perturbation data |
|---|---|---|
| What decides the score | dataset ≫ method; K | which perturbation ≫ K ≫ method |
| Best | CanSig integration; GeneNMF; nsNMF, LIGER | cNMF, scHPF, varnorm, fastTopics at small K; GeneNMF on multi-sample |
| Worst | log1pNMF, Spectra, CoGAPS | unweighted Frobenius at small K; Spectra |
| Disagrees | **log1pNMF**: last here | **log1pNMF**: near top for g01 |

The two consistent messages are **"don't use unweighted Frobenius at small K"** and **"per-sample + merge helps across cell lines"**. Everything else depends on the data and the K window. That supports the plan-v2 framing (assumptions × data conditions) over a single ranking.

---

## 9. Plan: the pan-cancer T/NK and B/plasma atlas

Details: [T/B atlas report (branch)](https://github.com/XX-114514/nmf_benchmark/blob/claude/tb-atlas-truth-gene-space/log/2026-12-14_tb_atlas_pooled_nmf/README_zh.md).

### 9.1 Goal and design

The goal is to see how the same NMF methods behave when the whole pan-cancer T/NK atlas (711,683 cells) and B/plasma atlas (220,115 cells) are factorised together. This uses the CanSig round-2 fast list: 8 packages and 15 variants, defaults only, K = 4, 6, 8, 10, 12, 15, 20. By user decision (12-08) there is **no scoring yet, only run behaviour**, and the reduced track (Spectra, brunet, nsNMF, CoGAPS) is not run.

```mermaid
flowchart LR
    A[37 sources<br/>13,056 shared genes] --> MAIN[main<br/>current HVG rule]
    A -->|drop 7 sources lacking IG/TCR constant genes| G30[g30<br/>30 sources, 13,779 genes]
    G30 -->|swap HVG rule only| G30S[g30s<br/>CanSig HVG rule]
    A -->|24 development sources only| DEV[dev<br/>fit here, test on 13 held-out]
    MAIN --> CMP{compare}
    G30 --> CMP
    G30S --> CMP
    DEV --> HO[projection to held-out sources]
```

| Scenario | Why | Runs done / planned (12-14) |
|---|---|---|
| main | first pass, all 37 sources | 316 / 322 (remaining: T/NK fastTopics and log1pNMF_long, ~47–58 h per run) |
| g30 | candidate genes include IG/TCR constant genes (user 12-13) | 240 / 322 |
| dev | clean development → held-out test (the main scenario used held-out sources) | 98 / 322 |
| g30s | same cells and genes as g30, CanSig's HVG rule (user 12-14) | 13 / 322 |

### 9.2 The gene-space problem, already diagnosed

![Fig. 10](figures/stage_report/fig10_tb_gene_space.png)

*Fig. 10. T/NK atlas: share of each reference gene set that enters the 4,000 input genes, under the current rule (grey) and under CanSig's rule (scanpy `seurat` flavor, batch = sample). This is the diagnostic run on the 37-source candidate set; the g30s scenario applies the same rule to the 30-source set. Wanted programs (proliferation, NK, Type 17, IFN) enter (blue), but so do contamination genes (red).*

- The current rule ranks genes by the raw variance of log1p CP10k within each source. On sparse counts this is **effectively a detection-rate filter**: almost every gene detected in > 10% of cells is kept, and none below 3%. MKI67, TOP2A, NK, Type 17 and germinal-centre markers are detected in only 1–6% of cells, so they never reach the input. Programs built on them **cannot be found or tested**.
- The CanSig line does not have this problem: it bins genes by mean and standardises dispersion within bins, per sample, and malignant cells have high proliferation.
- The CanSig rule overlaps the current input by only about 1/3 and lets in epithelial, stromal and myeloid contamination. That is why g30s is run *alongside* main and g30, not instead of them.

### 9.3 What is known from the main scenario (316 runs, 3,356 programs, unscored)

- A technical high-abundance housekeeping axis makes up 23% of T/NK programs and 14% of B programs (31–50% for unweighted methods). This is linked to the HVG rule.
- In B, about half of the fastTopics and scHPF programs are concentrated in a single source; LIGER has almost none.
- Heat-shock programs co-vary strongly between T and B cells of the same sample (Spearman 0.79–0.88). That points to a sample-level (dissociation) factor.
- Methods differ on the hard programs (IFN, proliferation, naive/Tcm), while easy ones (heat shock, cytotoxic, plasma) are found by all methods.
- Cost: T/NK scHPF memory grows linearly with K (~22 GB per K, ~460 GB at K = 20). fastTopics must run single-threaded (it segfaults when multithreaded) and takes 23–37 h per run. Frobenius-type methods take about 30 min per run.

### 9.4 Next steps for T/B

1. Finish g30, dev and g30s. Then compare main / g30 / g30s on the same summaries (housekeeping share, source concentration, marker programs) to separate the **gene-space** effect from the **method** effect.
2. **Truth only from literature and external data** (user 12-14: no planted programs). First Kang 2018 (IFN-β stimulated PBMC), Szabo 2019 (resting vs activated T cells) and Hao 2021 (CITE-seq protein as an orthogonal truth); then Yost 2019 (tumour TCR clonotypes). The 13 candidate datasets are described in `docs/外部真值数据说明.md` on the branch.
3. dev → held-out projection as the no-truth reproducibility check (G5).
4. Only then design a T/B score, reusing the logic from Sections 6.2–6.3 (within-sample correlation, null per K, held-out read-out).

---

## 10. Caveats that go with every conclusion

- **Circularity.** CanSig's truths were derived with scalop (Neftel, Wu), CCA (Ji) and Monocle2 (Kim). Spectra's Hallmark prior is circular for the db source and for the Jiang pathways.
- **Few evaluable truths.** The 0.5 reliability floor excludes 7 of 26 truths, 3 of them at the edge. Kim is left with 1 truth and Wu 4 is not evaluable. Whether to keep this floor is undecided.
- **A lenient null.** Random gene sets have no co-expression structure, so τ and μ₀ may be too low. There is no multiple-testing correction, so method differences of 0.01–0.03 are noise. The nature of the "generic axis" is unverified.
- **Unequal comparisons.** GeneNMF's number of meta-programs is not exactly K, and it has no W or H.
- **Confounding.** In Frangieh, condition = 10x channel, and the IFNγ arm has lower depth.
- **Only 4,000 HVGs.** Many database genes are absent; for example, only 22 of the 200 Hallmark p53 genes are in the sci-Plex 2 input.
- **Perturbation rankings are not stable across studies.** Split-half reliability is 0.62–0.87, but study-to-study rank correlation is only 0.03–0.47. Four of the six g01 scenarios come from Cook.
- **Variance numbers.** Fig. 7 uses the table recomputed on 12-12 (81 / 4.1 / 0.4%). The Chinese write-up of g02 still quotes the 12-09 values (82 / 3.6 / 0.3%).

---

## 11. Decisions made by the user

| Date | Decision |
|---|---|
| 12-03 | GeneNMF reported in both settings; scHPF and Spectra included |
| 12-04 | Malignant-cell and TME lines both continue; start with the CanSig data |
| 12-07 | Package defaults only; round 1 voided and rerun |
| 12-08 | Report both baselines; screening and redundancy rules as Claude recommended; rescore everything; add truth screening; use the directly usable external data first; stage 2 starts with perturbation data |
| 12-09 | Evaluate perturbations as "probability of finding a known program"; Frangieh 2021 for IFN; three truth sources side by side |
| 12-12 | Resubmit the missing runs and recompute the scores |
| 12-13 | Tirosh option A; T/B: drop the 7 sources without IG/TCR genes (g30) |
| 12-14 | T/B: no planted programs; run the dev scenario; new g30s scenario with CanSig's HVG rule, keeping main and g30 as controls |

## 12. Open decisions and questions for discussion

**Waiting for a decision**

1. Keep the 0.5 reliability floor for truths?
2. Run the dilution experiment, mixing treated cells into controls at 50 / 20 / 5 / 1% to draw detection-probability curves? It needs new NMF runs.
3. Score the 6 extra literature scenarios (Gojo, Venteicher, Tirosh, Filbin, Raghavan, van Galen)? They are already run.
4. Add CSI-GEP, which plan v2 lists as high priority but has not been run, and run CoGAPS on the external data (1–4 days per run)?
5. Merge the open branches.

**Questions for discussion**

1. On perturbation data the method explains 0.4% of the detection variance. Should the paper's main line move from "which method" to "which data conditions and which K"?
2. CanSig's integration + clustering pipelines lead on CanSig's own discrete-state truths. Is that a fair test for NMF, which produces continuous, overlapping programs? Should there be a score made for activity programs?
3. Should the simulation layer (generator C) remain the main evidence, as planned, or become a mechanism check behind the perturbation truth?
4. Should the HVG rule (marker coverage vs contamination) be treated as a benchmark factor in its own right?

---

## 13. Files

| Content | Location |
|---|---|
| Plan v2 | [log/2026-12-03_project_plan_v2_zh.md](log/2026-12-03_project_plan_v2_zh.md) |
| CanSig round 2 (defaults): code, parameter table, reports | [log/2026-12-07_cansig_round2_default_params/](log/2026-12-07_cansig_round2_default_params/README_zh.md) |
| CanSig score audit and the new score | [log/2026-12-08_cansig_scoring_analysis/](log/2026-12-08_cansig_scoring_analysis/README_zh.md) |
| External truth data: download and audit | [log/2026-12-08_external_truth_data/](log/2026-12-08_external_truth_data/README_zh.md) |
| ext_pilot runs | [log/2026-12-08_ext_pilot_runs/](log/2026-12-08_ext_pilot_runs/README_zh.md) |
| Perturbation scores g01–g03 | [log/2026-12-09_perturbation_scoring/](log/2026-12-09_perturbation_scoring/README_zh.md) |
| Known-program evaluation g04–g05; math of all methods and scores | [log/2026-12-09_known_program_eval/](log/2026-12-09_known_program_eval/README_zh.md) |
| Stage summary 12-13 (CoGAPS complete) | [branch claude/stage-summary-20261213](https://github.com/XX-114514/nmf_benchmark/blob/claude/stage-summary-20261213/log/2026-12-13_stage_summary/README_zh.md) |
| T/B atlas | [branch claude/tb-atlas-truth-gene-space](https://github.com/XX-114514/nmf_benchmark/blob/claude/tb-atlas-truth-gene-space/log/2026-12-14_tb_atlas_pooled_nmf/README_zh.md) |
| Figures of this report, their source tables (`_fig_*.tsv`) and the plotting script | [figures/stage_report/](figures/stage_report/) |

## References

- Barkmann F, et al. CanSig benchmarks methods for reproducible cancer cell state discovery from single-cell transcriptomic data. *Cancer Res* 2026; 86(4): 873–88. doi:10.1158/0008-5472.CAN-25-0940.
- Kotliar D, et al. Identifying gene expression programs of cell-type identity and cellular activity with single-cell RNA-Seq (cNMF). *eLife* 2019.
- Brunet JP, et al. Metagenes and molecular pattern discovery using matrix factorization. *PNAS* 2004.
- Pascual-Montano A, et al. Nonsmooth nonnegative matrix factorization (nsNMF). *IEEE TPAMI* 2006.
- DeBruine ZJ, et al. Fast and robust non-negative matrix factorization for single-cell experiments (RcppML). *bioRxiv* 2021.
- Carbonetto P, et al. Non-negative matrix factorization algorithms greatly improve topic model fits (fastTopics). *arXiv* 2021.
- Levitin HM, et al. De novo gene signature identification from single-cell RNA-seq with hierarchical Poisson factorization (scHPF). *Mol Syst Biol* 2019.
- Welch JD, et al. Single-cell multi-omic integration compares and contrasts features of brain cell identity (LIGER). *Cell* 2019.
- Kunes RZ, et al. Supervised discovery of interpretable gene programs from single-cell data (Spectra). *Nat Biotechnol* 2024.
- Stein-O'Brien GL, et al. Decomposing cell identity for transfer learning across cellular measurements, platforms, tissues, and species (CoGAPS). *Cell Syst* 2019.
- GeneNMF: https://github.com/carmonalab/GeneNMF
- Frangieh CJ, et al. Multimodal pooled Perturb-CITE-seq screens in patient models define mechanisms of cancer immune evasion. *Nat Genet* 2021.
- Srivatsan SR, et al. Massively multiplex chemical transcriptomics at single-cell resolution (sci-Plex). *Science* 2020.
- Cook DP, Vanderhyden BC. Context specificity of the EMT transcriptional response. *Nat Commun* 2020.
- Adamson B, et al. A multiplexed single-cell CRISPR screening platform enables systematic dissection of the unfolded protein response. *Cell* 2016.
- McFarland JM, et al. Multiplexed single-cell transcriptional response profiling to define cancer vulnerabilities and therapeutic mechanism of action (MIX-Seq). *Nat Commun* 2020.
- Jiang L, et al. Systematic reconstruction of molecular pathway signatures using scalable single-cell perturbation screens. *Nat Cell Biol* 2025.
- Kang HM, et al. Multiplexed droplet single-cell RNA-sequencing using natural genetic variation. *Nat Biotechnol* 2018.
