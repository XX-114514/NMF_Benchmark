# CanSig 数据上的 NMF 探索性实验：总报告

> 探索性实验，不是正式 benchmark：参数沿用 T/NK 工程预实验，未调参。所有得分按 CanSig 的代码计算（corrs.py + eval.get_score）。我们的方法默认取「特异性排序前 50 个基因」作为签名，并取种子中位数。真值签名本身由某些方法推导（Neftel：scalop；Ji：CCA；Kim：Monocle2；Wu：scalop 变体），存在循环论证。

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
| CoGAPS                            |   0.2  |
| LIGER_iNMF                        |   0.17 |
| LIGER_iNMF_seedconsensus          |   0.19 |
| NMF_brunet                        |   0.38 |
| NMF_nsNMF                         |   0.95 |
| RcppML                            |   0.74 |
| RcppML_seedconsensus              |   0.81 |
| cNMF                              |   0.46 |
| cNMF_density0.1                   |   0.45 |
| cNMF_n100                         |   0.44 |
| cNMF_n100_density0.1              |   0.44 |
| cNMF_seedconsensus                |   0.54 |
| fastTopics                        |   0.44 |
| fastTopics_seedconsensus          |   0.54 |
| log1pNMF                          |   0.07 |
| log1pNMF_seedconsensus            |   0    |
| sklearn_fro                       |   0.73 |
| sklearn_fro_long                  |   0.67 |
| sklearn_fro_seedconsensus         |   0.81 |
| sklearn_fro_varnorm               |   0.07 |
| sklearn_fro_varnorm_seedconsensus |   0    |
| sklearn_kl                        |   0.48 |
| sklearn_kl_seedconsensus          |   0.62 |

## 5. 单次运行与共识（Δk = 0，种子中位数）

共识减单次（正值表示共识更好）：

|                                                              |   count |   mean |    min |   max |
|:-------------------------------------------------------------|--------:|-------:|-------:|------:|
| ('LIGER_iNMF', 'LIGER_iNMF_seedconsensus')                   |       6 |  0.015 | -0.024 | 0.122 |
| ('RcppML', 'RcppML_seedconsensus')                           |       6 |  0.002 |  0     | 0.012 |
| ('cNMF', 'cNMF_density0.1')                                  |      16 |  0     |  0     | 0     |
| ('cNMF', 'cNMF_n100')                                        |      16 |  0.013 | -0.02  | 0.232 |
| ('cNMF', 'cNMF_seedconsensus')                               |       6 |  0.043 |  0     | 0.261 |
| ('cNMF_n100', 'cNMF_n100_density0.1')                        |      16 |  0     |  0     | 0     |
| ('fastTopics', 'fastTopics_seedconsensus')                   |       6 |  0.002 | -0.006 | 0.016 |
| ('log1pNMF', 'log1pNMF_seedconsensus')                       |       6 |  0.004 | -0.031 | 0.043 |
| ('sklearn_fro', 'sklearn_fro_seedconsensus')                 |       6 |  0.003 |  0     | 0.017 |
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

| method              |   runs |   median_s |   not_converged |
|:--------------------|-------:|-----------:|----------------:|
| CoGAPS              |     70 |     5450.7 |               0 |
| LIGER_iNMF          |    322 |       10   |               0 |
| NMF_brunet          |     70 |     2665.5 |              43 |
| NMF_nsNMF           |     70 |     3470.8 |              58 |
| RcppML              |    322 |       13.3 |              17 |
| cNMF                |    322 |       57.5 |               0 |
| cNMF_n100           |    126 |      230.1 |               0 |
| fastTopics          |    322 |      286.5 |               0 |
| log1pNMF            |    322 |      487.8 |               0 |
| sklearn_fro         |    322 |       12.2 |              73 |
| sklearn_fro_long    |    126 |        9.6 |               9 |
| sklearn_fro_varnorm |    322 |        2.5 |               0 |
| sklearn_kl          |    322 |      110.8 |               0 |

## 8. 种子一致性与选 K 指标

### ji_skin：种子一致性（10 个种子）

| method              |    3 |    4 |    5 |
|:--------------------|-----:|-----:|-----:|
| LIGER_iNMF          | 1    | 0.91 | 0.98 |
| RcppML              | 1    | 0.98 | 1    |
| cNMF                | 1    | 0.86 | 1    |
| fastTopics          | 1    | 0.87 | 1    |
| log1pNMF            | 0.99 | 0.78 | 0.76 |
| sklearn_fro         | 1    | 1    | 1    |
| sklearn_fro_varnorm | 1    | 1    | 1    |
| sklearn_kl          | 0.58 | 0.66 | 0.76 |

### kim_lung：种子一致性（10 个种子）

| method              |    3 |    4 |    5 |
|:--------------------|-----:|-----:|-----:|
| LIGER_iNMF          | 0.73 | 0.63 | 0.67 |
| RcppML              | 1    | 1    | 1    |
| cNMF                | 1    | 1    | 1    |
| fastTopics          | 1    | 0.8  | 0.82 |
| log1pNMF            | 0.78 | 0.9  | 0.65 |
| sklearn_fro         | 1    | 1    | 1    |
| sklearn_fro_varnorm | 1    | 1    | 1    |
| sklearn_kl          | 0.67 | 0.77 | 0.82 |

### neftel_10x_brain：种子一致性（10 个种子）

| method              |    4 |    5 |    6 |    7 |    8 |
|:--------------------|-----:|-----:|-----:|-----:|-----:|
| LIGER_iNMF          | 0.93 | 0.94 | 0.88 | 0.93 | 0.88 |
| RcppML              | 1    | 1    | 1    | 0.99 | 0.85 |
| cNMF                | 1    | 1    | 1    | 0.96 | 0.97 |
| fastTopics          | 0.93 | 0.91 | 0.93 | 0.9  | 0.98 |
| log1pNMF            | 0.77 | 0.81 | 0.86 | 0.81 | 0.79 |
| sklearn_fro         | 1    | 1    | 1    | 1    | 1    |
| sklearn_fro_varnorm | 1    | 1    | 0.9  | 0.96 | 0.92 |
| sklearn_kl          | 0.88 | 0.82 | 0.84 | 0.86 | 0.86 |

### neftel_smartseq2_brain：种子一致性（10 个种子）

| method              |    4 |    5 |    6 |    7 |    8 |
|:--------------------|-----:|-----:|-----:|-----:|-----:|
| LIGER_iNMF          | 0.75 | 0.77 | 0.72 | 0.77 | 0.7  |
| RcppML              | 1    | 1    | 1    | 0.99 | 1    |
| cNMF                | 0.97 | 1    | 1    | 0.93 | 1    |
| fastTopics          | 1    | 0.93 | 0.78 | 0.77 | 0.85 |
| log1pNMF            | 0.73 | 0.65 | 0.6  | 0.54 | 0.54 |
| sklearn_fro         | 1    | 0.87 | 0.96 | 0.96 | 0.94 |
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

