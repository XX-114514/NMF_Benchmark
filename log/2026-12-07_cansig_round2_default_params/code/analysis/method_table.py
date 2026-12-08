"""
method_table.py —— 本轮所有方法变体的名单、顺序和分组（分析脚本共用，保证各报告里的方法顺序一致）

列：方法名（= runs/<场景>/ 下的目录名）、所属软件、分组、一句话说明。
分组的含义：
  default      软件的纯默认设置，一次运行（默认初始化是确定性的，种子不起作用）
  multiseed    随机初始化，多个种子（用于种子一致性和跨种子共识）
  slow         耗时长，只跑种子 1
  semi         半监督（用了外部先验），不与无监督方法直接排名
  metaprogram  逐样本分解再聚成元程序（GeneNMF），只输出基因签名，没有 W、H
"""
METHODS = [
    # 方法名                         软件            分组           说明
    ("sklearn_fro",                 "scikit-learn", "multiseed",   "Frobenius，随机初始化，迭代上限 20000"),
    ("sklearn_fro_default",         "scikit-learn", "default",     "Frobenius，纯默认（nndsvda 初始化，max_iter 200）"),
    ("sklearn_kl",                  "scikit-learn", "multiseed",   "KL，随机初始化，迭代上限 20000"),
    ("sklearn_kl_default",          "scikit-learn", "default",     "KL，纯默认（nndsvda，max_iter 200）"),
    ("sklearn_fro_varnorm",         "scikit-learn", "multiseed",   "Frobenius + 基因缩放到单位方差，随机初始化"),
    ("sklearn_fro_varnorm_default", "scikit-learn", "default",     "Frobenius + 基因缩放，纯默认"),
    ("cNMF",                        "cNMF",         "multiseed",   "默认：100 次分解的共识，density 0.5"),
    ("RcppML",                      "RcppML",       "multiseed",   "默认 tol 1e-4、单起点；迭代上限 5000"),
    ("NMF_brunet",                  "NMF (R)",      "slow",        "KL 乘法更新；默认停止准则，迭代上限 10000"),
    ("NMF_nsNMF",                   "NMF (R)",      "slow",        "非平滑 NMF（θ = 0.5）；迭代上限 10000"),
    ("fastTopics",                  "fastTopics",   "default",     "默认流程：topicscore 初始化 + 100 EM + 100 SCD"),
    ("fastTopics_randinit",         "fastTopics",   "multiseed",   "同上，只把初始化改为随机"),
    ("log1pNMF",                    "log1pNMF",     "default",     "默认：rank1 初始化，maxiter 100"),
    ("log1pNMF_randinit",           "log1pNMF",     "multiseed",   "只把初始化改为随机"),
    ("log1pNMF_long",               "log1pNMF",     "default",     "只把 maxiter 提到 1000"),
    ("scHPF",                       "scHPF",        "multiseed",   "默认：5 个起点取最优，max_iter 1000"),
    ("CoGAPS",                      "CoGAPS",       "slow",        "默认：50000 次迭代"),
    ("LIGER_iNMF",                  "LIGER",        "multiseed",   "默认：λ = 5，30 次迭代"),
    ("Spectra",                     "Spectra",      "semi",        "半监督：Hallmark 先验，无细胞类型模式"),
    ("GeneNMF",                     "GeneNMF",      "metaprogram", "CanSig 的参数（复现 CanSig）"),
    ("GeneNMF_default",             "GeneNMF",      "metaprogram", "GeneNMF 0.4.0 自己的默认参数"),
]
METHOD_ORDER = [m[0] for m in METHODS]
GROUP = {m[0]: m[2] for m in METHODS}
SOFTWARE = {m[0]: m[1] for m in METHODS}
DESCRIPTION = {m[0]: m[3] for m in METHODS}
