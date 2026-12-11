# 已知程序评价汇总（known_program，自动生成）

做法和数值的归属见 `cansig_pilot/perturb/g04_known_program.py` 开头：思路和三种来源并列由用户 2026-12-09 决定，其余是 Claude 定的。

## 1 已知程序与筛查

| scenario | design | source | truth | primary | n_genes | n_genes_in_hvg | n_on | n_off | sep | evaluable | tau_K5 | tau_K10 | truth_extra_intact_vs_ko_in_stim | truth_extra_ko_stim_vs_control | truth_extra_rest_vs_off |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| cook_a549 | TGFB1_treated | de | de | True | 50 | 50 | 1071 | 471 | 0.78 | True | 0.46 | 0.47 |  |  |  |
| cook_a549 | TGFB1_treated | db | HALLMARK_TGF_BETA_SIGNALING | True | 49 | 31 | 1071 | 471 | 0.63 | True | 0.33 | 0.36 |  |  |  |
| cook_a549 | TGFB1_treated | db | HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION | False | 141 | 108 | 1071 | 471 | 0.74 | True | 0.42 | 0.44 |  |  |  |
| cook_a549 | TGFB1_treated | jiang | TGFB1_program1_down | True | 50 | 45 | 1071 | 471 | 0.77 | True | 0.44 | 0.45 |  |  |  |
| cook_a549 | TNF_treated | de | de | True | 50 | 47 | 1413 | 471 | 0.71 | True | 0.32 | 0.36 |  |  |  |
| cook_a549 | TNF_treated | db | HALLMARK_TNFA_SIGNALING_VIA_NFKB | True | 159 | 133 | 1413 | 471 | 0.55 | True | 0.30 | 0.33 |  |  |  |
| cook_a549 | TNF_treated | jiang | TNFA_program1_down | True | 50 | 38 | 1413 | 471 | 0.61 | True | 0.27 | 0.30 |  |  |  |
| cook_a549 | EGF_treated | de | de | True | 50 | 39 | 1413 | 471 | 0.46 | True | 0.19 | 0.21 |  |  |  |
| cook_du145 | TGFB1_treated | de | de | True | 50 | 46 | 1231 | 249 | 0.64 | True | 0.33 | 0.35 |  |  |  |
| cook_du145 | TGFB1_treated | db | HALLMARK_TGF_BETA_SIGNALING | True | 51 | 27 | 1231 | 249 | 0.37 | True | 0.19 | 0.22 |  |  |  |
| cook_du145 | TGFB1_treated | db | HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION | False | 135 | 104 | 1231 | 249 | 0.51 | True | 0.32 | 0.34 |  |  |  |
| cook_du145 | TGFB1_treated | jiang | TGFB1_program1_down | True | 50 | 40 | 1231 | 249 | 0.58 | True | 0.31 | 0.34 |  |  |  |
| cook_du145 | TNF_treated | de | de | True | 50 | 42 | 1410 | 464 | 0.68 | True | 0.24 | 0.26 |  |  |  |
| cook_du145 | TNF_treated | db | HALLMARK_TNFA_SIGNALING_VIA_NFKB | True | 167 | 133 | 1410 | 464 | 0.51 | True | 0.25 | 0.27 |  |  |  |
| cook_du145 | TNF_treated | jiang | TNFA_program1_down | True | 50 | 31 | 1410 | 464 | 0.55 | True | 0.23 | 0.24 |  |  |  |
| cook_du145 | EGF_treated | de | de | True | 50 | 40 | 1410 | 343 | 0.40 | True | 0.26 | 0.27 |  |  |  |
| cook_mcf7 | TGFB1_treated | de | de | True | 50 | 48 | 649 | 523 | 0.41 | True | 0.45 | 0.46 |  |  |  |
| cook_mcf7 | TGFB1_treated | db | HALLMARK_TGF_BETA_SIGNALING | True | 49 | 21 | 649 | 523 | 0.19 | False | 0.26 | 0.29 |  |  |  |
| cook_mcf7 | TGFB1_treated | db | HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION | False | 130 | 102 | 649 | 523 | 0.15 | False | 0.34 | 0.35 |  |  |  |
| cook_mcf7 | TGFB1_treated | jiang | TGFB1_program1_down | True | 50 | 41 | 649 | 523 | 0.22 | False | 0.36 | 0.39 |  |  |  |
| cook_mcf7 | TNF_treated | de | de | True | 50 | 47 | 1036 | 319 | 0.62 | True | 0.35 | 0.38 |  |  |  |
| cook_mcf7 | TNF_treated | db | HALLMARK_TNFA_SIGNALING_VIA_NFKB | True | 163 | 122 | 1036 | 319 | 0.28 | False | 0.38 | 0.41 |  |  |  |
| cook_mcf7 | TNF_treated | jiang | TNFA_program1_down | True | 50 | 36 | 1036 | 319 | 0.53 | True | 0.31 | 0.31 |  |  |  |
| cook_mcf7 | EGF_treated | de | de | True | 50 | 29 | 1146 | 400 | 0.42 | True | 0.26 | 0.27 |  |  |  |
| cook_ovca420 | TGFB1_treated | de | de | True | 50 | 50 | 335 | 68 | 0.63 | True | 0.56 | 0.63 |  |  |  |
| cook_ovca420 | TGFB1_treated | db | HALLMARK_TGF_BETA_SIGNALING | True | 51 | 28 | 335 | 68 | 0.55 | True | 0.38 | 0.39 |  |  |  |
| cook_ovca420 | TGFB1_treated | db | HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION | False | 124 | 88 | 335 | 68 | 0.57 | True | 0.52 | 0.58 |  |  |  |
| cook_ovca420 | TGFB1_treated | jiang | TGFB1_program1_down | True | 50 | 45 | 335 | 68 | 0.61 | True | 0.52 | 0.58 |  |  |  |
| cook_ovca420 | TNF_treated | de | de | True | 50 | 43 | 1414 | 237 | 0.56 | True | 0.31 | 0.35 |  |  |  |
| cook_ovca420 | TNF_treated | db | HALLMARK_TNFA_SIGNALING_VIA_NFKB | True | 164 | 130 | 1414 | 237 | 0.29 | False | 0.42 | 0.43 |  |  |  |
| cook_ovca420 | TNF_treated | jiang | TNFA_program1_down | True | 50 | 35 | 1414 | 237 | 0.48 | True | 0.29 | 0.32 |  |  |  |
| cook_ovca420 | EGF_treated | de | de | True | 50 | 46 | 668 | 238 | 0.38 | True | 0.56 | 0.59 |  |  |  |
| frangieh_ifng | IFNG_stim | de | de | True | 50 | 50 | 4127 | 4807 | 0.86 | True | 0.61 | 0.66 | 0.58 | 0.40 |  |
| frangieh_ifng | IFNG_stim | db | HALLMARK_INTERFERON_GAMMA_RESPONSE | True | 181 | 117 | 4127 | 4807 | 0.85 | True | 0.59 | 0.62 | 0.56 | 0.28 |  |
| frangieh_ifng | IFNG_stim | db | HALLMARK_INTERFERON_ALPHA_RESPONSE | False | 95 | 68 | 4127 | 4807 | 0.85 | True | 0.60 | 0.62 | 0.56 | 0.26 |  |
| frangieh_ifng | IFNG_stim | jiang | IFNG_program1_down | True | 50 | 42 | 4127 | 4807 | 0.85 | True | 0.61 | 0.64 | 0.57 | 0.39 |  |
| jiang_ifnb | IFNB_pathway_intact | de | de | True | 50 | 23 | 156 | 936 | 0.29 | False | 0.18 | 0.21 |  |  | 0.23 |
| jiang_ifnb | IFNB_pathway_intact | db | HALLMARK_INTERFERON_ALPHA_RESPONSE | True | 96 | 28 | 156 | 936 | 0.26 | False | 0.16 | 0.19 |  |  | 0.22 |
| jiang_ifnb | IFNB_pathway_intact | db | HALLMARK_INTERFERON_GAMMA_RESPONSE | False | 188 | 63 | 156 | 936 | 0.25 | False | 0.16 | 0.18 |  |  | 0.21 |
| jiang_ifnb | IFNB_pathway_intact | jiang | IFNB_program1_down | True | 50 | 27 | 156 | 936 | 0.26 | False | 0.21 | 0.22 |  |  | 0.23 |
| jiang_ifng | IFNG_pathway_intact | de | de | True | 50 | 22 | 162 | 810 | 0.42 | True | 0.17 | 0.18 |  |  | 0.31 |
| jiang_ifng | IFNG_pathway_intact | db | HALLMARK_INTERFERON_GAMMA_RESPONSE | True | 186 | 58 | 162 | 810 | 0.35 | True | 0.14 | 0.15 |  |  | 0.28 |
| jiang_ifng | IFNG_pathway_intact | db | HALLMARK_INTERFERON_ALPHA_RESPONSE | False | 96 | 31 | 162 | 810 | 0.36 | True | 0.15 | 0.15 |  |  | 0.27 |
| jiang_ifng | IFNG_pathway_intact | jiang | IFNG_program1_down | True | 50 | 20 | 162 | 810 | 0.40 | True | 0.19 | 0.21 |  |  | 0.30 |
| jiang_tgfb | TGFB_pathway_intact | de | de | True | 50 | 28 | 186 | 372 | 0.53 | True | 0.17 | 0.18 |  |  | 0.15 |
| jiang_tgfb | TGFB_pathway_intact | db | HALLMARK_TGF_BETA_SIGNALING | True | 53 | 14 | 186 | 372 | 0.14 | False | 0.07 | 0.09 |  |  | 0.06 |
| jiang_tgfb | TGFB_pathway_intact | db | HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION | False | 188 | 68 | 186 | 372 | 0.25 | False | 0.18 | 0.20 |  |  | 0.08 |
| jiang_tgfb | TGFB_pathway_intact | jiang | TGFB1_program1_down | True | 50 | 29 | 186 | 372 | 0.27 | False | 0.23 | 0.23 |  |  | 0.10 |
| jiang_tnfa | TNFA_pathway_intact | de | de | True | 50 | 33 | 174 | 174 | 0.69 | True | 0.20 | 0.21 |  |  | 0.15 |
| jiang_tnfa | TNFA_pathway_intact | db | HALLMARK_TNFA_SIGNALING_VIA_NFKB | True | 194 | 83 | 174 | 174 | 0.41 | True | 0.18 | 0.20 |  |  | 0.10 |
| jiang_tnfa | TNFA_pathway_intact | jiang | TNFA_program1_down | True | 50 | 31 | 174 | 174 | 0.43 | True | 0.22 | 0.23 |  |  | 0.11 |
| mixseq_pool24 | Idasanutlin_6h | de | de | True | 50 | 17 | 1272 | 1272 | 0.51 | True | 0.37 | 0.38 |  |  |  |
| mixseq_pool24 | Idasanutlin_6h | db | HALLMARK_P53_PATHWAY | True | 190 | 98 | 1272 | 1272 | 0.04 | False | 0.18 | 0.18 |  |  |  |
| mixseq_pool24 | Idasanutlin_24h | de | de | True | 50 | 23 | 1272 | 1267 | 0.51 | True | 0.29 | 0.31 |  |  |  |
| mixseq_pool24 | Idasanutlin_24h | db | HALLMARK_P53_PATHWAY | True | 190 | 98 | 1272 | 1267 | 0.16 | False | 0.18 | 0.18 |  |  |  |
| mixseq_pool24 | Bortezomib_6h | de | de | True | 50 | 42 | 1272 | 1272 | 0.86 | True | 0.48 | 0.49 |  |  |  |
| mixseq_pool24 | Bortezomib_6h | db | HALLMARK_UNFOLDED_PROTEIN_RESPONSE | True | 106 | 36 | 1272 | 1272 | 0.42 | True | 0.26 | 0.27 |  |  |  |
| mixseq_pool24 | Bortezomib_24h | de | de | True | 50 | 50 | 1069 | 1267 | 0.85 | True | 0.47 | 0.48 |  |  |  |
| mixseq_pool24 | Bortezomib_24h | db | HALLMARK_UNFOLDED_PROTEIN_RESPONSE | True | 106 | 36 | 1069 | 1267 | 0.59 | True | 0.26 | 0.27 |  |  |  |
| mixseq_pool24 | Trametinib_6h | de | de | True | 50 | 15 | 1255 | 1272 | 0.43 | True | 0.34 | 0.36 |  |  |  |
| mixseq_pool24 | Trametinib_24h | de | de | True | 50 | 41 | 1272 | 1267 | 0.68 | True | 0.28 | 0.30 |  |  |  |
| sciplex2_a549 | Nutlin_high | de | de | True | 50 | 20 | 748 | 334 | 0.68 | True | 0.29 | 0.30 |  |  |  |
| sciplex2_a549 | Nutlin_high | db | HALLMARK_P53_PATHWAY | True | 192 | 22 | 748 | 334 | 0.32 | True | 0.01 | 0.07 |  |  |  |
| sciplex2_a549 | SAHA_high | de | de | True | 50 | 38 | 1002 | 334 | 0.71 | True | 0.49 | 0.52 |  |  |  |
| sciplex2_a549 | Dex_high | de | de | True | 50 | 27 | 1002 | 334 | 0.63 | True | 0.38 | 0.40 |  |  |  |
| sciplex2_a549 | BMS_high | de | de | True | 50 | 36 | 558 | 334 | 0.68 | True | 0.50 | 0.55 |  |  |  |

## 2 每个已知程序的检出概率（全部方法、全部运行合并）

| scenario | design | source | truth | evaluable | n_runs | p_detect | p_hit_cell | p_hit_gene | r_best | tau | ov | sep_best | extra_intact_vs_ko_in_stim | extra_ko_stim_vs_control | extra_rest_vs_off |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| cook_a549 | EGF_treated | de | de | True | 359.00 | 0.29 | 0.86 | 0.29 | 0.41 | 0.19 | 2.18 | 0.16 |  |  |  |
| cook_a549 | TGFB1_treated | db | HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION | True | 359.00 | 0.94 | 0.99 | 0.94 | 0.70 | 0.43 | 11.65 | 0.75 |  |  |  |
| cook_a549 | TGFB1_treated | db | HALLMARK_TGF_BETA_SIGNALING | True | 359.00 | 0.12 | 0.99 | 0.13 | 0.50 | 0.34 | 1.93 | 0.75 |  |  |  |
| cook_a549 | TGFB1_treated | de | de | True | 359.00 | 0.97 | 0.99 | 0.97 | 0.82 | 0.46 | 14.52 | 0.75 |  |  |  |
| cook_a549 | TGFB1_treated | jiang | TGFB1_program1_down | True | 359.00 | 0.88 | 0.99 | 0.88 | 0.72 | 0.43 | 6.38 | 0.75 |  |  |  |
| cook_a549 | TNF_treated | db | HALLMARK_TNFA_SIGNALING_VIA_NFKB | True | 359.00 | 0.63 | 0.98 | 0.64 | 0.46 | 0.31 | 10.19 | 0.50 |  |  |  |
| cook_a549 | TNF_treated | de | de | True | 359.00 | 0.65 | 0.98 | 0.65 | 0.59 | 0.33 | 7.89 | 0.50 |  |  |  |
| cook_a549 | TNF_treated | jiang | TNFA_program1_down | True | 359.00 | 0.63 | 0.79 | 0.63 | 0.49 | 0.28 | 6.60 | 0.50 |  |  |  |
| cook_du145 | EGF_treated | de | de | True | 363.00 | 0.05 | 0.76 | 0.05 | 0.34 | 0.27 | 1.05 | 0.08 |  |  |  |
| cook_du145 | TGFB1_treated | db | HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION | True | 363.00 | 0.80 | 0.86 | 0.80 | 0.55 | 0.33 | 10.04 | 0.53 |  |  |  |
| cook_du145 | TGFB1_treated | db | HALLMARK_TGF_BETA_SIGNALING | True | 363.00 | 0.72 | 0.87 | 0.72 | 0.31 | 0.21 | 2.91 | 0.53 |  |  |  |
| cook_du145 | TGFB1_treated | de | de | True | 363.00 | 0.83 | 0.88 | 0.83 | 0.69 | 0.34 | 11.08 | 0.53 |  |  |  |
| cook_du145 | TGFB1_treated | jiang | TGFB1_program1_down | True | 363.00 | 0.80 | 0.87 | 0.80 | 0.58 | 0.32 | 6.31 | 0.53 |  |  |  |
| cook_du145 | TNF_treated | db | HALLMARK_TNFA_SIGNALING_VIA_NFKB | True | 363.00 | 0.14 | 0.22 | 0.32 | 0.22 | 0.26 | 4.95 | 0.11 |  |  |  |
| cook_du145 | TNF_treated | de | de | True | 363.00 | 0.45 | 0.68 | 0.45 | 0.37 | 0.25 | 3.65 | 0.23 |  |  |  |
| cook_du145 | TNF_treated | jiang | TNFA_program1_down | True | 363.00 | 0.13 | 0.59 | 0.13 | 0.25 | 0.23 | 1.45 | 0.21 |  |  |  |
| cook_mcf7 | EGF_treated | de | de | True | 341.00 | 0.37 | 0.60 | 0.45 | 0.25 | 0.26 | 2.20 | 0.06 |  |  |  |
| cook_mcf7 | TGFB1_treated | db | HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION | False | 341.00 | 0.27 | 0.98 | 0.27 | 0.48 | 0.34 | 3.33 | 0.18 |  |  |  |
| cook_mcf7 | TGFB1_treated | db | HALLMARK_TGF_BETA_SIGNALING | False | 341.00 | 0.02 | 0.92 | 0.02 | 0.35 | 0.27 | 0.76 | 0.18 |  |  |  |
| cook_mcf7 | TGFB1_treated | de | de | True | 341.00 | 0.45 | 0.98 | 0.46 | 0.64 | 0.44 | 3.44 | 0.18 |  |  |  |
| cook_mcf7 | TGFB1_treated | jiang | TGFB1_program1_down | False | 341.00 | 0.16 | 0.95 | 0.16 | 0.53 | 0.36 | 1.94 | 0.18 |  |  |  |
| cook_mcf7 | TNF_treated | db | HALLMARK_TNFA_SIGNALING_VIA_NFKB | False | 341.00 | 0.21 | 0.98 | 0.21 | 0.51 | 0.39 | 3.44 | 0.19 |  |  |  |
| cook_mcf7 | TNF_treated | de | de | True | 341.00 | 0.34 | 0.88 | 0.34 | 0.48 | 0.36 | 3.31 | 0.26 |  |  |  |
| cook_mcf7 | TNF_treated | jiang | TNFA_program1_down | True | 341.00 | 0.45 | 0.94 | 0.45 | 0.44 | 0.30 | 3.25 | 0.26 |  |  |  |
| cook_ovca420 | EGF_treated | de | de | True | 342.00 | 0.40 | 0.99 | 0.41 | 0.77 | 0.57 | 3.40 | 0.13 |  |  |  |
| cook_ovca420 | TGFB1_treated | db | HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION | True | 342.00 | 0.92 | 0.99 | 0.93 | 0.77 | 0.54 | 8.68 | 0.55 |  |  |  |
| cook_ovca420 | TGFB1_treated | db | HALLMARK_TGF_BETA_SIGNALING | True | 342.00 | 0.49 | 0.99 | 0.49 | 0.54 | 0.38 | 2.61 | 0.58 |  |  |  |
| cook_ovca420 | TGFB1_treated | de | de | True | 342.00 | 0.85 | 0.97 | 0.86 | 0.83 | 0.60 | 8.70 | 0.55 |  |  |  |
| cook_ovca420 | TGFB1_treated | jiang | TGFB1_program1_down | True | 342.00 | 0.81 | 0.99 | 0.81 | 0.78 | 0.55 | 5.83 | 0.57 |  |  |  |
| cook_ovca420 | TNF_treated | db | HALLMARK_TNFA_SIGNALING_VIA_NFKB | False | 342.00 | 0.75 | 0.99 | 0.75 | 0.58 | 0.42 | 7.09 | 0.05 |  |  |  |
| cook_ovca420 | TNF_treated | de | de | True | 342.00 | 0.16 | 0.50 | 0.17 | 0.34 | 0.32 | 2.32 | 0.09 |  |  |  |
| cook_ovca420 | TNF_treated | jiang | TNFA_program1_down | True | 342.00 | 0.16 | 0.80 | 0.16 | 0.35 | 0.30 | 1.83 | 0.08 |  |  |  |
| frangieh_ifng | IFNG_stim | db | HALLMARK_INTERFERON_ALPHA_RESPONSE | True | 363.00 | 0.88 | 0.88 | 0.88 | 0.76 | 0.59 | 8.92 | 0.78 | 0.51 | 0.43 |  |
| frangieh_ifng | IFNG_stim | db | HALLMARK_INTERFERON_GAMMA_RESPONSE | True | 363.00 | 0.88 | 0.88 | 0.88 | 0.75 | 0.59 | 15.14 | 0.78 | 0.51 | 0.43 |  |
| frangieh_ifng | IFNG_stim | de | de | True | 363.00 | 0.88 | 0.88 | 0.88 | 0.82 | 0.62 | 14.41 | 0.78 | 0.51 | 0.43 |  |
| frangieh_ifng | IFNG_stim | jiang | IFNG_program1_down | True | 363.00 | 0.87 | 0.88 | 0.87 | 0.78 | 0.60 | 7.59 | 0.78 | 0.51 | 0.43 |  |
| jiang_ifnb | IFNB_pathway_intact | db | HALLMARK_INTERFERON_ALPHA_RESPONSE | False | 392.00 | 0.26 | 0.29 | 0.29 | 0.11 | 0.17 | 2.50 | 0.06 |  |  | 0.04 |
| jiang_ifnb | IFNB_pathway_intact | db | HALLMARK_INTERFERON_GAMMA_RESPONSE | False | 392.00 | 0.21 | 0.22 | 0.36 | 0.06 | 0.17 | 3.46 | 0.05 |  |  | 0.04 |
| jiang_ifnb | IFNB_pathway_intact | de | de | False | 392.00 | 0.15 | 0.24 | 0.15 | 0.10 | 0.19 | 1.38 | 0.05 |  |  | 0.04 |
| jiang_ifnb | IFNB_pathway_intact | jiang | IFNB_program1_down | False | 392.00 | 0.21 | 0.37 | 0.21 | 0.25 | 0.22 | 2.12 | 0.05 |  |  | 0.04 |
| jiang_ifng | IFNG_pathway_intact | db | HALLMARK_INTERFERON_ALPHA_RESPONSE | True | 392.00 | 0.26 | 0.29 | 0.31 | 0.10 | 0.15 | 1.63 | 0.05 |  |  | 0.04 |
| jiang_ifng | IFNG_pathway_intact | db | HALLMARK_INTERFERON_GAMMA_RESPONSE | True | 392.00 | 0.12 | 0.14 | 0.32 | 0.02 | 0.15 | 2.42 | 0.05 |  |  | 0.04 |
| jiang_ifng | IFNG_pathway_intact | de | de | True | 392.00 | 0.11 | 0.20 | 0.13 | 0.07 | 0.17 | 0.89 | 0.04 |  |  | 0.04 |
| jiang_ifng | IFNG_pathway_intact | jiang | IFNG_program1_down | True | 392.00 | 0.03 | 0.35 | 0.03 | 0.19 | 0.20 | 0.46 | 0.06 |  |  | 0.04 |
| jiang_tgfb | TGFB_pathway_intact | db | HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION | False | 408.00 | 0.92 | 0.97 | 0.93 | 0.33 | 0.18 | 9.57 | 0.10 |  |  | 0.03 |
| jiang_tgfb | TGFB_pathway_intact | db | HALLMARK_TGF_BETA_SIGNALING | False | 408.00 | 0.00 | 0.03 | 0.01 | -0.06 | 0.08 | 0.48 | 0.06 |  |  | 0.02 |
| jiang_tgfb | TGFB_pathway_intact | de | de | True | 408.00 | 0.55 | 0.98 | 0.55 | 0.31 | 0.17 | 3.26 | 0.11 |  |  | 0.04 |
| jiang_tgfb | TGFB_pathway_intact | jiang | TGFB1_program1_down | False | 408.00 | 0.70 | 0.98 | 0.70 | 0.35 | 0.23 | 2.99 | 0.11 |  |  | 0.04 |
| jiang_tnfa | TNFA_pathway_intact | db | HALLMARK_TNFA_SIGNALING_VIA_NFKB | True | 394.00 | 0.29 | 0.42 | 0.52 | 0.21 | 0.19 | 4.64 | 0.15 |  |  | 0.03 |
| jiang_tnfa | TNFA_pathway_intact | de | de | True | 394.00 | 0.24 | 0.60 | 0.25 | 0.26 | 0.20 | 2.29 | 0.15 |  |  | 0.04 |
| jiang_tnfa | TNFA_pathway_intact | jiang | TNFA_program1_down | True | 394.00 | 0.12 | 0.63 | 0.12 | 0.29 | 0.22 | 0.91 | 0.15 |  |  | 0.04 |
| mixseq_pool24 | Bortezomib_24h | db | HALLMARK_UNFOLDED_PROTEIN_RESPONSE | True | 403.00 | 0.89 | 0.98 | 0.90 | 0.40 | 0.26 | 3.90 | 0.84 |  |  |  |
| mixseq_pool24 | Bortezomib_24h | de | de | True | 403.00 | 0.98 | 1.00 | 0.98 | 0.77 | 0.47 | 16.41 | 0.84 |  |  |  |
| mixseq_pool24 | Bortezomib_6h | db | HALLMARK_UNFOLDED_PROTEIN_RESPONSE | True | 403.00 | 0.89 | 0.98 | 0.90 | 0.40 | 0.26 | 3.90 | 0.85 |  |  |  |
| mixseq_pool24 | Bortezomib_6h | de | de | True | 403.00 | 0.97 | 1.00 | 0.97 | 0.76 | 0.49 | 15.27 | 0.86 |  |  |  |
| mixseq_pool24 | Idasanutlin_24h | db | HALLMARK_P53_PATHWAY | False | 403.00 | 0.16 | 0.31 | 0.19 | 0.18 | 0.18 | 3.05 | 0.17 |  |  |  |
| mixseq_pool24 | Idasanutlin_24h | de | de | True | 403.00 | 0.32 | 0.66 | 0.35 | 0.33 | 0.30 | 3.01 | 0.22 |  |  |  |
| mixseq_pool24 | Idasanutlin_6h | db | HALLMARK_P53_PATHWAY | False | 403.00 | 0.16 | 0.31 | 0.19 | 0.18 | 0.18 | 3.05 | 0.17 |  |  |  |
| mixseq_pool24 | Idasanutlin_6h | de | de | True | 403.00 | 0.28 | 0.60 | 0.29 | 0.46 | 0.37 | 1.96 | 0.28 |  |  |  |
| mixseq_pool24 | Trametinib_24h | de | de | True | 403.00 | 0.20 | 0.32 | 0.21 | 0.30 | 0.29 | 2.27 | 0.22 |  |  |  |
| mixseq_pool24 | Trametinib_6h | de | de | True | 403.00 | 0.28 | 0.65 | 0.31 | 0.44 | 0.35 | 1.92 | 0.24 |  |  |  |
| sciplex2_a549 | BMS_high | de | de | True | 334.00 | 0.56 | 0.97 | 0.56 | 0.72 | 0.52 | 2.49 | 0.42 |  |  |  |
| sciplex2_a549 | Dex_high | de | de | True | 334.00 | 0.76 | 0.78 | 0.76 | 0.60 | 0.38 | 9.74 | 0.37 |  |  |  |
| sciplex2_a549 | Nutlin_high | db | HALLMARK_P53_PATHWAY | True | 334.00 | 0.42 | 0.55 | 0.60 | 0.07 | 0.04 | 2.66 | 0.32 |  |  |  |
| sciplex2_a549 | Nutlin_high | de | de | True | 334.00 | 0.65 | 0.65 | 0.71 | 0.39 | 0.29 | 7.93 | 0.43 |  |  |  |
| sciplex2_a549 | SAHA_high | de | de | True | 334.00 | 0.93 | 0.99 | 0.93 | 0.78 | 0.50 | 11.10 | 0.68 |  |  |  |

## 3 单样本场景：cook_a549, cook_du145, cook_mcf7, cook_ovca420, frangieh_ifng, sciplex2_a549

参加比较的方法 15 个（在全部 6 个场景都有运行；不计 ['NMF_brunet', 'NMF_nsNMF']）；未参加：['NMF_brunet', 'NMF_nsNMF']。可评的主签名个数：{'db': 4, 'de': 8, 'jiang': 3}。

### 3.1 检出概率（可评的主签名等权平均）

| method | db | de | jiang | mean |
|---|---|---|---|---|
| fastTopics_randinit | 0.61 | 0.68 | 0.62 | 0.64 |
| scHPF | 0.56 | 0.66 | 0.67 | 0.63 |
| fastTopics | 0.59 | 0.68 | 0.61 | 0.63 |
| sklearn_fro_varnorm | 0.58 | 0.60 | 0.66 | 0.61 |
| sklearn_fro_varnorm_default | 0.57 | 0.57 | 0.67 | 0.60 |
| cNMF | 0.51 | 0.64 | 0.63 | 0.60 |
| sklearn_kl | 0.48 | 0.60 | 0.63 | 0.57 |
| sklearn_kl_default | 0.48 | 0.60 | 0.57 | 0.55 |
| log1pNMF_long | 0.42 | 0.48 | 0.62 | 0.51 |
| sklearn_fro | 0.42 | 0.48 | 0.55 | 0.48 |
| sklearn_fro_default | 0.39 | 0.46 | 0.55 | 0.47 |
| log1pNMF_randinit | 0.35 | 0.47 | 0.56 | 0.46 |
| log1pNMF | 0.34 | 0.48 | 0.56 | 0.46 |
| RcppML | 0.39 | 0.42 | 0.52 | 0.44 |
| Spectra | 0.39 | 0.45 | 0.15 | 0.33 |

### 3.2 r_best

| method | db | de | jiang | mean |
|---|---|---|---|---|
| fastTopics | 0.45 | 0.62 | 0.59 | 0.55 |
| fastTopics_randinit | 0.45 | 0.62 | 0.58 | 0.55 |
| scHPF | 0.45 | 0.61 | 0.58 | 0.55 |
| sklearn_fro_varnorm | 0.44 | 0.60 | 0.57 | 0.54 |
| sklearn_fro_varnorm_default | 0.44 | 0.59 | 0.57 | 0.54 |
| cNMF | 0.43 | 0.60 | 0.57 | 0.54 |
| sklearn_kl | 0.43 | 0.60 | 0.57 | 0.53 |
| sklearn_kl_default | 0.42 | 0.59 | 0.56 | 0.52 |
| log1pNMF_long | 0.38 | 0.58 | 0.54 | 0.50 |
| log1pNMF_randinit | 0.38 | 0.58 | 0.53 | 0.50 |
| log1pNMF | 0.36 | 0.57 | 0.53 | 0.49 |
| RcppML | 0.36 | 0.52 | 0.51 | 0.46 |
| sklearn_fro | 0.35 | 0.53 | 0.51 | 0.46 |
| sklearn_fro_default | 0.35 | 0.52 | 0.52 | 0.46 |
| Spectra | 0.36 | 0.46 | 0.34 | 0.39 |

### 3.3 检出概率按 K 分段（三种来源平均）

| method | K2-4 | K5-8 | K9-12 | mean |
|---|---|---|---|---|
| cNMF | 0.58 | 0.65 | 0.73 | 0.65 |
| scHPF | 0.57 | 0.77 | 0.83 | 0.73 |
| sklearn_fro_varnorm_default | 0.54 | 0.69 | 0.71 | 0.65 |
| fastTopics_randinit | 0.54 | 0.73 | 0.88 | 0.72 |
| sklearn_fro_varnorm | 0.54 | 0.68 | 0.79 | 0.67 |
| fastTopics | 0.54 | 0.74 | 0.86 | 0.71 |
| sklearn_kl | 0.49 | 0.66 | 0.79 | 0.65 |
| log1pNMF_randinit | 0.47 | 0.57 | 0.63 | 0.55 |
| log1pNMF_long | 0.45 | 0.59 | 0.69 | 0.57 |
| sklearn_kl_default | 0.40 | 0.72 | 0.74 | 0.62 |
| log1pNMF | 0.34 | 0.59 | 0.60 | 0.51 |
| Spectra | 0.31 | 0.33 | 0.55 | 0.40 |
| sklearn_fro | 0.18 | 0.50 | 0.75 | 0.48 |
| sklearn_fro_default | 0.17 | 0.48 | 0.72 | 0.46 |
| RcppML | 0.13 | 0.47 | 0.70 | 0.43 |

### 3.4 三种来源之间方法排序的 Spearman 相关

| level_0 | source | db | de | jiang |
|---|---|---|---|---|
| p_detect | db | 1.00 | 0.84 | 0.69 |
| p_detect | de | 0.84 | 1.00 | 0.72 |
| p_detect | jiang | 0.69 | 0.72 | 1.00 |
| r_best | db | 1.00 | 0.90 | 0.95 |
| r_best | de | 0.90 | 1.00 | 0.95 |
| r_best | jiang | 0.95 | 0.95 | 1.00 |

### 3.5 与其他评分的方法排序比较

cansig_data = CanSig 数据（文献签名）上的 S_adj（去通用轴）；g02_r_cv_Hn = 同一组场景上处理标签 / 剂量的留出相关。

| method | known_p_detect | known_r_best | known_p_detect_K2-4 | cansig_data_Sadj_within_noaxis | g02_r_cv_Hn |
|---|---|---|---|---|---|
| fastTopics_randinit | 0.64 | 0.55 | 0.54 | 0.25 | 0.40 |
| scHPF | 0.63 | 0.55 | 0.57 | 0.27 | 0.40 |
| fastTopics | 0.63 | 0.55 | 0.54 | 0.25 | 0.40 |
| sklearn_fro_varnorm | 0.61 | 0.54 | 0.54 | 0.30 | 0.39 |
| sklearn_fro_varnorm_default | 0.60 | 0.54 | 0.54 | 0.28 | 0.38 |
| cNMF | 0.60 | 0.54 | 0.58 | 0.28 | 0.40 |
| sklearn_kl | 0.57 | 0.53 | 0.49 | 0.28 | 0.39 |
| sklearn_kl_default | 0.55 | 0.52 | 0.40 | 0.29 | 0.38 |
| log1pNMF_long | 0.51 | 0.50 | 0.45 | 0.16 | 0.40 |
| sklearn_fro | 0.48 | 0.46 | 0.18 | 0.26 | 0.33 |
| sklearn_fro_default | 0.47 | 0.46 | 0.17 | 0.26 | 0.33 |
| log1pNMF_randinit | 0.46 | 0.50 | 0.47 | 0.17 | 0.39 |
| log1pNMF | 0.46 | 0.49 | 0.34 | 0.17 | 0.39 |
| RcppML | 0.44 | 0.46 | 0.13 | 0.26 | 0.33 |
| Spectra | 0.33 | 0.39 | 0.31 | 0.22 | 0.30 |

Spearman 相关：

| index | known_p_detect | known_r_best | known_p_detect_K2-4 | cansig_data_Sadj_within_noaxis | g02_r_cv_Hn |
|---|---|---|---|---|---|
| known_p_detect | 1.00 | 0.94 | 0.82 | 0.43 | 0.68 |
| known_r_best | 0.94 | 1.00 | 0.85 | 0.33 | 0.74 |
| known_p_detect_K2-4 | 0.82 | 0.85 | 1.00 | 0.37 | 0.75 |
| cansig_data_Sadj_within_noaxis | 0.43 | 0.33 | 0.37 | 1.00 | -0.04 |
| g02_r_cv_Hn | 0.68 | 0.74 | 0.75 | -0.04 | 1.00 |

## 4 多样本场景：jiang_ifnb, jiang_ifng, jiang_tgfb, jiang_tnfa, mixseq_pool24

参加比较的方法 18 个（在全部 5 个场景都有运行；不计 ['NMF_brunet', 'NMF_nsNMF']）；未参加：['NMF_brunet', 'NMF_nsNMF']。可评的主签名个数：{'db': 4, 'de': 9, 'jiang': 2}。

### 4.1 检出概率（可评的主签名等权平均）

| method | db | de | jiang | mean |
|---|---|---|---|---|
| GeneNMF | 0.94 | 0.55 | 0.39 | 0.63 |
| Spectra | 0.64 | 0.60 | 0.41 | 0.55 |
| GeneNMF_default | 0.82 | 0.42 | 0.14 | 0.46 |
| sklearn_kl_default | 0.57 | 0.46 | 0.10 | 0.38 |
| sklearn_fro_varnorm | 0.62 | 0.40 | 0.05 | 0.36 |
| sklearn_fro | 0.45 | 0.49 | 0.10 | 0.35 |
| fastTopics_randinit | 0.57 | 0.41 | 0.05 | 0.34 |
| sklearn_kl | 0.54 | 0.46 | 0.02 | 0.34 |
| sklearn_fro_varnorm_default | 0.57 | 0.38 | 0.05 | 0.33 |
| scHPF | 0.53 | 0.42 | 0.02 | 0.32 |
| cNMF | 0.55 | 0.41 | 0.00 | 0.32 |
| LIGER_iNMF | 0.42 | 0.54 | 0.00 | 0.32 |
| fastTopics | 0.50 | 0.40 | 0.00 | 0.30 |
| RcppML | 0.37 | 0.47 | 0.07 | 0.30 |
| log1pNMF_long | 0.52 | 0.29 | 0.00 | 0.27 |
| sklearn_fro_default | 0.35 | 0.46 | 0.00 | 0.27 |
| log1pNMF | 0.50 | 0.30 | 0.00 | 0.27 |
| log1pNMF_randinit | 0.45 | 0.30 | 0.00 | 0.25 |

### 4.2 r_best

| method | db | de | jiang | mean |
|---|---|---|---|---|
| GeneNMF | 0.40 | 0.50 | 0.41 | 0.44 |
| GeneNMF_default | 0.35 | 0.45 | 0.35 | 0.38 |
| Spectra | 0.39 | 0.38 | 0.30 | 0.36 |
| sklearn_fro_varnorm_default | 0.29 | 0.39 | 0.24 | 0.31 |
| LIGER_iNMF | 0.25 | 0.44 | 0.23 | 0.31 |
| sklearn_fro_varnorm | 0.29 | 0.39 | 0.24 | 0.31 |
| cNMF | 0.27 | 0.39 | 0.25 | 0.30 |
| sklearn_kl_default | 0.24 | 0.42 | 0.21 | 0.29 |
| sklearn_fro | 0.24 | 0.41 | 0.21 | 0.29 |
| sklearn_kl | 0.24 | 0.42 | 0.20 | 0.29 |
| fastTopics_randinit | 0.23 | 0.41 | 0.21 | 0.29 |
| RcppML | 0.24 | 0.41 | 0.20 | 0.28 |
| scHPF | 0.22 | 0.42 | 0.19 | 0.28 |
| sklearn_fro_default | 0.23 | 0.41 | 0.19 | 0.28 |
| fastTopics | 0.22 | 0.40 | 0.18 | 0.27 |
| log1pNMF | 0.22 | 0.37 | 0.20 | 0.27 |
| log1pNMF_long | 0.20 | 0.37 | 0.20 | 0.26 |
| log1pNMF_randinit | 0.19 | 0.36 | 0.20 | 0.25 |

### 4.3 检出概率按 K 分段（三种来源平均）

| method | K2-4 | K5-8 | K9-12 | mean |
|---|---|---|---|---|
| GeneNMF | 0.47 | 0.67 | 0.70 | 0.61 |
| sklearn_fro_varnorm_default | 0.44 | 0.27 | 0.34 | 0.35 |
| GeneNMF_default | 0.39 | 0.44 | 0.53 | 0.45 |
| sklearn_fro_varnorm | 0.38 | 0.27 | 0.43 | 0.36 |
| Spectra | 0.35 | 0.50 | 0.74 | 0.53 |
| sklearn_kl_default | 0.34 | 0.28 | 0.50 | 0.37 |
| log1pNMF_randinit | 0.31 | 0.21 | 0.25 | 0.26 |
| LIGER_iNMF | 0.29 | 0.31 | 0.35 | 0.32 |
| cNMF | 0.29 | 0.29 | 0.38 | 0.32 |
| sklearn_kl | 0.29 | 0.29 | 0.41 | 0.33 |
| RcppML | 0.28 | 0.19 | 0.41 | 0.30 |
| sklearn_fro | 0.28 | 0.20 | 0.52 | 0.33 |
| log1pNMF | 0.28 | 0.27 | 0.26 | 0.27 |
| fastTopics | 0.28 | 0.29 | 0.32 | 0.30 |
| sklearn_fro_default | 0.28 | 0.19 | 0.34 | 0.27 |
| fastTopics_randinit | 0.27 | 0.28 | 0.44 | 0.33 |
| scHPF | 0.27 | 0.30 | 0.38 | 0.31 |
| log1pNMF_long | 0.25 | 0.26 | 0.30 | 0.27 |

### 4.4 三种来源之间方法排序的 Spearman 相关

| level_0 | source | db | de | jiang |
|---|---|---|---|---|
| p_detect | db | 1.00 | 0.06 | 0.62 |
| p_detect | de | 0.06 | 1.00 | 0.57 |
| p_detect | jiang | 0.62 | 0.57 | 1.00 |
| r_best | db | 1.00 | 0.41 | 0.87 |
| r_best | de | 0.41 | 1.00 | 0.25 |
| r_best | jiang | 0.87 | 0.25 | 1.00 |

### 4.5 与其他评分的方法排序比较

cansig_data = CanSig 数据（文献签名）上的 S_adj（去通用轴）；g02_r_cv_Hn = 同一组场景上处理标签 / 剂量的留出相关。

| method | known_p_detect | known_r_best | known_p_detect_K2-4 | cansig_data_Sadj_within_noaxis | g02_r_cv_Hn |
|---|---|---|---|---|---|
| GeneNMF | 0.63 | 0.44 | 0.47 | 0.37 |  |
| Spectra | 0.55 | 0.36 | 0.35 | 0.22 | 0.32 |
| GeneNMF_default | 0.46 | 0.38 | 0.39 | 0.33 |  |
| sklearn_kl_default | 0.38 | 0.29 | 0.34 | 0.29 | 0.24 |
| sklearn_fro_varnorm | 0.36 | 0.31 | 0.38 | 0.30 | 0.26 |
| sklearn_fro | 0.35 | 0.29 | 0.28 | 0.26 | 0.27 |
| fastTopics_randinit | 0.34 | 0.29 | 0.27 | 0.25 | 0.25 |
| sklearn_kl | 0.34 | 0.29 | 0.29 | 0.28 | 0.24 |
| sklearn_fro_varnorm_default | 0.33 | 0.31 | 0.44 | 0.28 | 0.28 |
| scHPF | 0.32 | 0.28 | 0.27 | 0.27 | 0.22 |
| cNMF | 0.32 | 0.30 | 0.29 | 0.28 | 0.28 |
| LIGER_iNMF | 0.32 | 0.31 | 0.29 | 0.32 | 0.29 |
| fastTopics | 0.30 | 0.27 | 0.28 | 0.25 | 0.24 |
| RcppML | 0.30 | 0.28 | 0.28 | 0.26 | 0.28 |
| log1pNMF_long | 0.27 | 0.26 | 0.25 | 0.16 | 0.27 |
| sklearn_fro_default | 0.27 | 0.28 | 0.28 | 0.26 | 0.27 |
| log1pNMF | 0.27 | 0.27 | 0.28 | 0.17 | 0.27 |
| log1pNMF_randinit | 0.25 | 0.25 | 0.31 | 0.17 | 0.26 |

Spearman 相关：

| index | known_p_detect | known_r_best | known_p_detect_K2-4 | cansig_data_Sadj_within_noaxis | g02_r_cv_Hn |
|---|---|---|---|---|---|
| known_p_detect | 1.00 | 0.83 | 0.57 | 0.62 | -0.04 |
| known_r_best | 0.83 | 1.00 | 0.76 | 0.77 | 0.47 |
| known_p_detect_K2-4 | 0.57 | 0.76 | 1.00 | 0.62 | 0.31 |
| cansig_data_Sadj_within_noaxis | 0.62 | 0.77 | 0.62 | 1.00 | 0.04 |
| g02_r_cv_Hn | -0.04 | 0.47 | 0.31 | 0.04 | 1.00 |
