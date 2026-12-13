# CanSig 数据上的 NMF 探索性实验：总报告

> 探索性实验，不是正式 benchmark：第二轮，各方法一律用软件默认参数（见 cansig_pilot/docs/参数对照表.md）。所有得分按 CanSig 的代码计算（corrs.py + eval.get_score）。我们的方法默认取「特异性排序前 50 个基因」作为签名，并取种子中位数。真值签名本身由某些方法推导（Neftel：scalop；Ji：CCA；Kim：Monocle2；Wu：scalop 变体），存在循环论证。

## 0. 锚点：用同一套代码重算 CanSig 自己的方法

- 单细胞得分：336 条，与 CanSig 保存值的中位差 0.008，最大差 0.099（3CA 数据在 2025-02 有更新，预处理后的矩阵与 CanSig 当时不完全相同）；
- bulk 得分：中位差 0.0000，最大差 0.0000（bulk 数据直接取自 CanSig 的 Zenodo，应完全一致）。

## 1. CanSig 式得分热图（单细胞，CanSig-code 口径）

每个签名集两张图：上图为按特异性排序取前 50 个基因，下图为按原始载荷排序取前 50 个基因（CanSig 自己的方法和 GeneNMF 在两张图中相同）。

### ji_3

![](fig1_heatmap_sc_ji_3.png)

![](fig1b_heatmap_sc_raw_ji_3.png)

### kim_3

![](fig1_heatmap_sc_kim_3.png)

![](fig1b_heatmap_sc_raw_kim_3.png)

### neftel_4

![](fig1_heatmap_sc_neftel_4.png)

![](fig1b_heatmap_sc_raw_neftel_4.png)

### neftel_6

![](fig1_heatmap_sc_neftel_6.png)

![](fig1b_heatmap_sc_raw_neftel_6.png)

### wu_4

![](fig1_heatmap_sc_wu_4.png)

![](fig1b_heatmap_sc_raw_wu_4.png)

### wu_6

![](fig1_heatmap_sc_wu_6.png)

![](fig1b_heatmap_sc_raw_wu_6.png)

## 2. bulk（TCGA）得分热图

### kim_3

![](fig2_heatmap_bulk_kim_3.png)

### neftel_4

![](fig2_heatmap_bulk_neftel_4.png)

### neftel_6

![](fig2_heatmap_bulk_neftel_6.png)

### wu_4

![](fig2_heatmap_bulk_wu_4.png)

### wu_6

![](fig2_heatmap_bulk_wu_6.png)

## 3. 单次运行的随机性：Δk = 0 时各种子的得分分布

![](fig3_seeds_ji_3__ji_skin.png)

![](fig3_seeds_kim_3__bischoff_lung.png)

![](fig3_seeds_kim_3__kim_lung.png)

![](fig3_seeds_kim_3__laughney_lung.png)

![](fig3_seeds_neftel_4__couturier_brain.png)

![](fig3_seeds_neftel_4__neftel_10x_brain.png)

![](fig3_seeds_neftel_4__neftel_smartseq2_brain.png)

![](fig3_seeds_neftel_4__wang_brain.png)

![](fig3_seeds_neftel_4__yuan_brain.png)

![](fig3_seeds_neftel_6__couturier_brain.png)

![](fig3_seeds_neftel_6__neftel_10x_brain.png)

![](fig3_seeds_neftel_6__neftel_smartseq2_brain.png)

![](fig3_seeds_neftel_6__wang_brain.png)

![](fig3_seeds_neftel_6__yuan_brain.png)

![](fig3_seeds_wu_4__wu_breast.png)

![](fig3_seeds_wu_6__wu_breast.png)

## 4. 签名提取方式的影响（特异性排序 vs 原始载荷排序）

![](fig4_extraction.png)

特异性排序得分高于原始载荷排序的运行比例：

| method                            |   比例 |
|:----------------------------------|-------:|
| CoGAPS                            |   0.18 |
| LIGER_iNMF                        |   0.17 |
| LIGER_iNMF_seedconsensus          |   0.19 |
| NMF_brunet                        |   0.39 |
| NMF_nsNMF                         |   0.95 |
| RcppML                            |   0.71 |
| RcppML_seedconsensus              |   0.77 |
| Spectra                           |   0.57 |
| cNMF                              |   0.47 |
| cNMF_density0.1                   |   0.46 |
| cNMF_seedconsensus                |   0.54 |
| fastTopics                        |   0.46 |
| fastTopics_randinit               |   0.44 |
| fastTopics_randinit_seedconsensus |   0.58 |
| log1pNMF                          |   0.08 |
| log1pNMF_long                     |   0.04 |
| log1pNMF_randinit                 |   0.08 |
| log1pNMF_randinit_seedconsensus   |   0.04 |
| scHPF                             |   0.52 |
| scHPF_seedconsensus               |   0.58 |
| sklearn_fro                       |   0.72 |
| sklearn_fro_default               |   0.7  |
| sklearn_fro_seedconsensus         |   0.77 |
| sklearn_fro_varnorm               |   0.07 |
| sklearn_fro_varnorm_default       |   0.1  |
| sklearn_fro_varnorm_seedconsensus |   0    |
| sklearn_kl                        |   0.48 |
| sklearn_kl_default                |   0.46 |
| sklearn_kl_seedconsensus          |   0.62 |

## 5. 单次运行与共识（Δk = 0，种子中位数）

共识减单次（正值表示共识更好）：

|                                                              |   count |   mean |    min |   max |
|:-------------------------------------------------------------|--------:|-------:|-------:|------:|
| ('LIGER_iNMF', 'LIGER_iNMF_seedconsensus')                   |       6 |  0.015 | -0.024 | 0.122 |
| ('RcppML', 'RcppML_seedconsensus')                           |       6 | -0.002 | -0.008 | 0.007 |
| ('cNMF', 'cNMF_density0.1')                                  |      16 |  0     |  0     | 0     |
| ('cNMF', 'cNMF_seedconsensus')                               |       6 |  0.024 |  0     | 0.144 |
| ('fastTopics_randinit', 'fastTopics_randinit_seedconsensus') |       6 | -0.01  | -0.057 | 0.01  |
| ('log1pNMF_randinit', 'log1pNMF_randinit_seedconsensus')     |       6 | -0.005 | -0.069 | 0.057 |
| ('scHPF', 'scHPF_seedconsensus')                             |       6 |  0.006 | -0.009 | 0.043 |
| ('sklearn_fro', 'sklearn_fro_seedconsensus')                 |       6 |  0.005 |  0     | 0.028 |
| ('sklearn_fro_varnorm', 'sklearn_fro_varnorm_seedconsensus') |       6 | -0.021 | -0.126 | 0     |
| ('sklearn_kl', 'sklearn_kl_seedconsensus')                   |       6 | -0.019 | -0.109 | 0.018 |

## 6. 得分随 K 的变化（K = 2–12，种子中位数）

![](fig6_K_ji_3__ji_skin.png)

![](fig6_K_kim_3__bischoff_lung.png)

![](fig6_K_kim_3__kim_lung.png)

![](fig6_K_kim_3__laughney_lung.png)

![](fig6_K_neftel_4__couturier_brain.png)

![](fig6_K_neftel_4__neftel_10x_brain.png)

![](fig6_K_neftel_4__neftel_smartseq2_brain.png)

![](fig6_K_neftel_4__wang_brain.png)

![](fig6_K_neftel_4__yuan_brain.png)

![](fig6_K_neftel_6__couturier_brain.png)

![](fig6_K_neftel_6__neftel_10x_brain.png)

![](fig6_K_neftel_6__neftel_smartseq2_brain.png)

![](fig6_K_neftel_6__wang_brain.png)

![](fig6_K_neftel_6__yuan_brain.png)

![](fig6_K_wu_4__wu_breast.png)

![](fig6_K_wu_6__wu_breast.png)

## 7. 运行时间与收敛

![](fig7_runtime.png)

| method                      |   runs |   median_s |   not_converged |
|:----------------------------|-------:|-----------:|----------------:|
| CoGAPS                      |     70 |   148707   |               0 |
| LIGER_iNMF                  |    322 |        9.7 |               0 |
| NMF_brunet                  |     70 |     2987.5 |               0 |
| NMF_nsNMF                   |     70 |    15324.2 |              18 |
| RcppML                      |    322 |        1.8 |               0 |
| Spectra                     |     70 |     5542.5 |               0 |
| cNMF                        |    322 |      269.9 |               0 |
| fastTopics                  |     70 |      328.9 |              33 |
| fastTopics_randinit         |    322 |      299.6 |             160 |
| log1pNMF                    |     70 |      240.5 |              70 |
| log1pNMF_long               |     70 |     2756.9 |              49 |
| log1pNMF_randinit           |    322 |      262.9 |             322 |
| scHPF                       |    322 |      433.5 |               0 |
| sklearn_fro                 |    322 |       11.2 |               0 |
| sklearn_fro_default         |     70 |        4.3 |              21 |
| sklearn_fro_varnorm         |    322 |        2.4 |               0 |
| sklearn_fro_varnorm_default |     70 |        2.7 |               7 |
| sklearn_kl                  |    322 |      107.9 |               0 |
| sklearn_kl_default          |     70 |      126.8 |               6 |

## 8. 种子一致性与选 K 指标

### ji_skin：种子一致性（10 个种子）

| method              |    3 |    4 |    5 |
|:--------------------|-----:|-----:|-----:|
| LIGER_iNMF          | 1    | 0.91 | 0.98 |
| RcppML              | 0.99 | 0.95 | 0.94 |
| cNMF                | 1    | 0.97 | 1    |
| fastTopics_randinit | 1    | 0.87 | 1    |
| log1pNMF_randinit   | 0.92 | 0.68 | 0.61 |
| scHPF               | 0.99 | 0.93 | 0.95 |
| sklearn_fro         | 1    | 1    | 1    |
| sklearn_fro_varnorm | 1    | 1    | 1    |
| sklearn_kl          | 0.58 | 0.66 | 0.76 |

### kim_lung：种子一致性（10 个种子）

| method              |    3 |    4 |    5 |
|:--------------------|-----:|-----:|-----:|
| LIGER_iNMF          | 0.73 | 0.63 | 0.67 |
| RcppML              | 0.98 | 0.99 | 0.94 |
| cNMF                | 1    | 1    | 1    |
| fastTopics_randinit | 0.93 | 1    | 0.76 |
| log1pNMF_randinit   | 0.56 | 0.84 | 0.59 |
| scHPF               | 0.81 | 0.92 | 0.87 |
| sklearn_fro         | 1    | 1    | 1    |
| sklearn_fro_varnorm | 1    | 1    | 1    |
| sklearn_kl          | 0.67 | 0.77 | 0.82 |

### neftel_10x_brain：种子一致性（10 个种子）

| method              |    4 |    5 |    6 |    7 |    8 |
|:--------------------|-----:|-----:|-----:|-----:|-----:|
| LIGER_iNMF          | 0.93 | 0.94 | 0.88 | 0.93 | 0.88 |
| RcppML              | 0.99 | 0.99 | 0.96 | 0.94 | 0.82 |
| cNMF                | 1    | 1    | 1    | 0.99 | 0.99 |
| fastTopics_randinit | 0.81 | 0.72 | 0.9  | 0.86 | 0.93 |
| log1pNMF_randinit   | 0.77 | 0.75 | 0.76 | 0.69 | 0.63 |
| scHPF               | 0.98 | 0.94 | 0.94 | 0.91 | 0.93 |
| sklearn_fro         | 1    | 1    | 1    | 1    | 1    |
| sklearn_fro_varnorm | 1    | 1    | 0.9  | 0.96 | 0.92 |
| sklearn_kl          | 0.88 | 0.82 | 0.84 | 0.86 | 0.86 |

### neftel_smartseq2_brain：种子一致性（10 个种子）

| method              |    4 |    5 |    6 |    7 |    8 |
|:--------------------|-----:|-----:|-----:|-----:|-----:|
| LIGER_iNMF          | 0.75 | 0.77 | 0.72 | 0.77 | 0.7  |
| RcppML              | 0.99 | 1    | 0.99 | 0.95 | 0.97 |
| cNMF                | 0.97 | 1    | 1    | 1    | 1    |
| fastTopics_randinit | 1    | 0.84 | 0.76 | 0.89 | 0.84 |
| log1pNMF_randinit   | 0.7  | 0.65 | 0.59 | 0.52 | 0.52 |
| scHPF               | 0.97 | 0.84 | 0.78 | 0.83 | 0.84 |
| sklearn_fro         | 1    | 1    | 1    | 1    | 0.96 |
| sklearn_fro_varnorm | 0.93 | 1    | 0.91 | 0.87 | 0.89 |
| sklearn_kl          | 0.86 | 0.73 | 0.68 | 0.71 | 0.73 |

### bischoff_lung：选 K 指标

![](../k_selection/bischoff_lung/k_curves.png)

### couturier_brain：选 K 指标

![](../k_selection/couturier_brain/k_curves.png)

### ji_skin：选 K 指标

![](../k_selection/ji_skin/k_curves.png)

### kim_lung：选 K 指标

![](../k_selection/kim_lung/k_curves.png)

### laughney_lung：选 K 指标

![](../k_selection/laughney_lung/k_curves.png)

### neftel_10x_brain：选 K 指标

![](../k_selection/neftel_10x_brain/k_curves.png)

### neftel_smartseq2_brain：选 K 指标

![](../k_selection/neftel_smartseq2_brain/k_curves.png)

### wang_brain：选 K 指标

![](../k_selection/wang_brain/k_curves.png)

### wu_breast：选 K 指标

![](../k_selection/wu_breast/k_curves.png)

### yuan_brain：选 K 指标

![](../k_selection/yuan_brain/k_curves.png)

