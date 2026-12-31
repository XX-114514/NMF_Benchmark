# 运行情况汇总（2026-12-13 19:44）

不打分。分母是任务表里计划的任务数。耗时是单次运行的拟合时间（cNMF 为 8 个进程并行的墙钟时间，其余单线程）。

任务表：quick_tnk, slow_tnk, cnmf_tnk, quick_b, slow_b, cnmf_b, long_b, long_tnk；共 322 个任务：完成 315，运行中 4，排队中 3


## tnk_atlas

| 方法 | 计划 | 完成 | 检查有问题 | 运行中 | 排队 | 失败 | 收敛 / 未收敛 | 拟合耗时 中位数 | 最长 | 峰值内存 |
|---|---|---|---|---|---|---|---|---|---|---|
| sklearn_fro | 21 | 21 | 0 | 0 | 0 | 0 | 21 / 0 | 25.0 分钟 | 1.6 小时 | 27.2 GB |
| sklearn_fro_varnorm | 21 | 21 | 0 | 0 | 0 | 0 | 21 / 0 | 26.1 分钟 | 2.4 小时 | 27.2 GB |
| RcppML | 21 | 21 | 0 | 0 | 0 | 0 | 21 / 0 | 26.8 分钟 | 1.4 小时 | 22.7 GB |
| LIGER_iNMF | 21 | 21 | 0 | 0 | 0 | 0 | 0 / 0 | 31.1 分钟 | 1.1 小时 | 36.5 GB |
| sklearn_fro_default | 7 | 7 | 0 | 0 | 0 | 0 | 2 / 5 | 18.2 分钟 | 34.3 分钟 | 27.5 GB |
| sklearn_fro_varnorm_default | 7 | 7 | 0 | 0 | 0 | 0 | 3 / 4 | 18.5 分钟 | 34.5 分钟 | 27.5 GB |
| sklearn_kl | 7 | 7 | 0 | 0 | 0 | 0 | 7 / 0 | 9.9 小时 | 17.4 小时 | 42.5 GB |
| sklearn_kl_default | 7 | 7 | 0 | 0 | 0 | 0 | 7 / 0 | 7.6 小时 | 10.9 小时 | 42.6 GB |
| fastTopics | 7 | 4 | 0 | 0 | 3 | 0 | 4 / 0 | 32.3 小时 | 36.9 小时 | 59.7 GB |
| fastTopics_randinit | 7 | 7 | 0 | 0 | 0 | 0 | 5 / 2 | 23.3 小时 | 36.7 小时 | 68.5 GB |
| log1pNMF | 7 | 7 | 0 | 0 | 0 | 0 | 0 / 7 | 4.7 小时 | 8.9 小时 | 65.0 GB |
| log1pNMF_randinit | 7 | 7 | 0 | 0 | 0 | 0 | 0 / 7 | 5.8 小时 | 9.1 小时 | 60.8 GB |
| scHPF | 7 | 7 | 0 | 0 | 0 | 0 | 7 / 0 | 17.9 小时 | 36.6 小时 | 459.0 GB |
| cNMF | 7 | 7 | 0 | 0 | 0 | 0 | 0 / 0 | 12.2 小时 | 33.8 小时 | 29.6 GB |
| log1pNMF_long | 7 | 3 | 0 | 4 | 0 | 0 | 3 / 0 | 46.7 小时 | 47.2 小时 | 65.0 GB |

## bplasma_atlas

| 方法 | 计划 | 完成 | 检查有问题 | 运行中 | 排队 | 失败 | 收敛 / 未收敛 | 拟合耗时 中位数 | 最长 | 峰值内存 |
|---|---|---|---|---|---|---|---|---|---|---|
| sklearn_fro | 21 | 21 | 0 | 0 | 0 | 0 | 21 / 0 | 4.8 分钟 | 23.4 分钟 | 8.7 GB |
| sklearn_fro_varnorm | 21 | 21 | 0 | 0 | 0 | 0 | 21 / 0 | 7.6 分钟 | 1.1 小时 | 8.7 GB |
| RcppML | 21 | 21 | 0 | 0 | 0 | 0 | 21 / 0 | 1.8 分钟 | 5.0 分钟 | 7.3 GB |
| LIGER_iNMF | 21 | 21 | 0 | 0 | 0 | 0 | 0 / 0 | 6.9 分钟 | 10.5 分钟 | 11.9 GB |
| sklearn_fro_default | 7 | 7 | 0 | 0 | 0 | 0 | 7 / 0 | 2.2 分钟 | 8.5 分钟 | 8.8 GB |
| sklearn_fro_varnorm_default | 7 | 7 | 0 | 0 | 0 | 0 | 1 / 6 | 5.5 分钟 | 10.3 分钟 | 8.8 GB |
| sklearn_kl | 7 | 7 | 0 | 0 | 0 | 0 | 7 / 0 | 2.8 小时 | 6.3 小时 | 13.5 GB |
| sklearn_kl_default | 7 | 7 | 0 | 0 | 0 | 0 | 7 / 0 | 2.3 小时 | 4.1 小时 | 13.6 GB |
| fastTopics | 7 | 7 | 0 | 0 | 0 | 0 | 3 / 4 | 12.3 小时 | 17.2 小时 | 20.3 GB |
| fastTopics_randinit | 7 | 7 | 0 | 0 | 0 | 0 | 5 / 2 | 5.8 小时 | 8.5 小时 | 21.6 GB |
| log1pNMF | 7 | 7 | 0 | 0 | 0 | 0 | 0 / 7 | 2.5 小时 | 6.0 小时 | 20.6 GB |
| log1pNMF_randinit | 7 | 7 | 0 | 0 | 0 | 0 | 0 / 7 | 2.5 小时 | 4.6 小时 | 19.2 GB |
| scHPF | 7 | 7 | 0 | 0 | 0 | 0 | 7 / 0 | 6.7 小时 | 19.7 小时 | 144.7 GB |
| cNMF | 7 | 7 | 0 | 0 | 0 | 0 | 0 / 0 | 2.4 小时 | 19.1 小时 | 9.6 GB |
| log1pNMF_long | 7 | 7 | 0 | 0 | 0 | 0 | 3 / 4 | 32.2 小时 | 45.0 小时 | 20.6 GB |

## 程序的来源集中度（描述，不是评分）

对每个程序：使用度最多的那个来源占该程序总使用度的比例，除以这个来源的细胞占比。比值远大于 1 表示这个程序集中在一个来源。

| 场景 | 方法 | 程序数 | 最大来源占比 > 0.5 的程序比例 | 富集比中位数 | 富集比 > 3 的程序比例 |
|---|---|---|---|---|---|
| tnk_atlas | sklearn_fro | 225 | 0.08 | 1.24 | 0.10 |
| tnk_atlas | sklearn_fro_varnorm | 225 | 0.00 | 1.22 | 0.16 |
| tnk_atlas | RcppML | 225 | 0.08 | 1.26 | 0.12 |
| tnk_atlas | LIGER_iNMF | 225 | 0.00 | 1.08 | 0.00 |
| tnk_atlas | sklearn_fro_default | 75 | 0.08 | 1.26 | 0.09 |
| tnk_atlas | sklearn_fro_varnorm_default | 75 | 0.00 | 1.15 | 0.13 |
| tnk_atlas | sklearn_kl | 75 | 0.03 | 1.25 | 0.11 |
| tnk_atlas | sklearn_kl_default | 75 | 0.00 | 1.23 | 0.12 |
| tnk_atlas | fastTopics | 28 | 0.07 | 1.51 | 0.14 |
| tnk_atlas | fastTopics_randinit | 75 | 0.04 | 1.38 | 0.16 |
| tnk_atlas | log1pNMF | 75 | 0.00 | 1.11 | 0.05 |
| tnk_atlas | log1pNMF_randinit | 75 | 0.00 | 1.11 | 0.08 |
| tnk_atlas | scHPF | 75 | 0.04 | 1.41 | 0.15 |
| tnk_atlas | cNMF | 75 | 0.00 | 1.27 | 0.08 |
| bplasma_atlas | sklearn_fro | 225 | 0.07 | 1.60 | 0.23 |
| bplasma_atlas | sklearn_fro_varnorm | 225 | 0.00 | 1.97 | 0.23 |
| bplasma_atlas | RcppML | 225 | 0.10 | 1.64 | 0.28 |
| bplasma_atlas | LIGER_iNMF | 225 | 0.00 | 1.42 | 0.04 |
| bplasma_atlas | sklearn_fro_default | 75 | 0.08 | 1.60 | 0.23 |
| bplasma_atlas | sklearn_fro_varnorm_default | 75 | 0.00 | 2.02 | 0.23 |
| bplasma_atlas | sklearn_kl | 75 | 0.01 | 2.06 | 0.20 |
| bplasma_atlas | sklearn_kl_default | 75 | 0.01 | 2.03 | 0.17 |
| bplasma_atlas | fastTopics | 75 | 0.05 | 3.16 | 0.55 |
| bplasma_atlas | fastTopics_randinit | 75 | 0.04 | 3.13 | 0.53 |
| bplasma_atlas | log1pNMF | 75 | 0.00 | 1.81 | 0.13 |
| bplasma_atlas | log1pNMF_randinit | 75 | 0.00 | 1.86 | 0.11 |
| bplasma_atlas | scHPF | 75 | 0.05 | 3.07 | 0.52 |
| bplasma_atlas | cNMF | 75 | 0.00 | 1.93 | 0.19 |
| bplasma_atlas | log1pNMF_long | 75 | 0.00 | 1.83 | 0.13 |
| tnk_atlas | log1pNMF_long | 18 | 0.00 | 1.01 | 0.00 |
