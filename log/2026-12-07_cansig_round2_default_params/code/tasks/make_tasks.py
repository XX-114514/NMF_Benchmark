"""
make_tasks.py —— 生成全部任务表（每行 = 一次运行：场景 × 方法 × K × 种子）

用法：python3 tasks/make_tasks.py        （在 cansig_pilot/ 目录下运行；输出 tasks/*.tsv）

一、K 的网格
  核心 K：CanSig 的口径是真值签名数 k 以及 k+1、k+2。
      GBM（真值 Neftel 4 个 / 6 个状态）→ K = 4–8；LUAD（Kim 3 个）→ 3–5；SCC（Ji 3 个）→ 3–5；BRCA（Wu 4 / 6 个）→ 4–8
  扩展 K：4 个主数据集（CanSig 用来"发现"真值的那 4 个）额外跑 K = 2–12，用来研究得分和选 K 指标随 K 的变化。

二、种子
  多种子组（随机初始化的方法）：核心 K 上，4 个主数据集 10 个种子，其余 6 个数据集 3 个种子；扩展 K 上 3 个种子。
  单次组：默认初始化是确定性的变体（种子不起作用）以及耗时很长的方法，只跑种子 1。

三、任务表按"需要多少资源"分开，每张表对应 slurm/submit_runs.sh 里的一行：
  fast.tsv      单核、内存小、几分钟到 1–2 小时
  nmfpkg.tsv    R 包 NMF 的 brunet / nsNMF：需要稠密矩阵，内存大，单次可达十几小时
  cogaps.tsv    CoGAPS 默认 50000 次迭代：单次 1–4 天，放 long 分区
  spectra.tsv   Spectra：4 线程
  genenmf.tsv   GeneNMF：每行 = 场景 × 种子 × 变体（一次运行内部自己扫 k，再对多个元程序数聚类）
"""
import itertools
import pathlib

HERE = pathlib.Path(__file__).parent

CORE_K = {
    "neftel_smartseq2_brain": range(4, 9), "neftel_10x_brain": range(4, 9), "kim_lung": range(3, 6), "ji_skin": range(3, 6),
    "yuan_brain": range(4, 9), "couturier_brain": range(4, 9), "wang_brain": range(4, 9),
    "bischoff_lung": range(3, 6), "laughney_lung": range(3, 6), "wu_breast": range(4, 9),
}
MAIN4 = ["neftel_smartseq2_brain", "neftel_10x_brain", "kim_lung", "ji_skin"]
ALL_K = range(2, 13)

# 多种子组：初始化是随机的，种子起作用
MULTISEED = ["sklearn_fro", "sklearn_kl", "sklearn_fro_varnorm", "RcppML", "cNMF", "LIGER_iNMF",
             "fastTopics_randinit", "log1pNMF_randinit", "scHPF"]
# 单次组（快）：软件的纯默认设置，默认初始化是确定性的；log1pNMF_long 只把迭代上限提高
SINGLE_FAST = ["sklearn_fro_default", "sklearn_kl_default", "sklearn_fro_varnorm_default",
               "fastTopics", "log1pNMF", "log1pNMF_long"]
NMFPKG = ["NMF_brunet", "NMF_nsNMF"]


def grid(scenario):
    """返回这个场景要跑的 [(K, 是否核心 K)]。"""
    Ks = ALL_K if scenario in MAIN4 else CORE_K[scenario]
    return [(K, K in CORE_K[scenario]) for K in Ks]


def write(name, rows):
    with open(HERE / name, "w") as f:
        f.write("task\tscenario\tmethod\tK\tseed\n")
        for i, r in enumerate(rows, 1):
            f.write(f"{i}\t" + "\t".join(map(str, r)) + "\n")
    print(f"{name}: {len(rows)} 个任务")


fast = []
for sc in CORE_K:
    for K, is_core in grid(sc):
        n_seeds = 10 if (sc in MAIN4 and is_core) else 3
        fast += [(sc, m, K, s) for m in MULTISEED for s in range(1, n_seeds + 1)]
        fast += [(sc, m, K, 1) for m in SINGLE_FAST]
fast.sort(key=lambda r: (r[1] not in ("log1pNMF_long", "cNMF", "log1pNMF_randinit"), -r[2]))   # 较慢的先开始
write("fast.tsv", fast)

single = [(sc, K) for sc in CORE_K for K, _ in grid(sc)]
big_first = lambda r: (r[0] not in ("wu_breast", "couturier_brain", "kim_lung", "ji_skin"), -r[2])
write("nmfpkg.tsv", sorted([(sc, m, K, 1) for sc, K in single for m in NMFPKG], key=big_first))
write("cogaps.tsv", sorted([(sc, "CoGAPS", K, 1) for sc, K in single], key=big_first))
write("spectra.tsv", sorted([(sc, "Spectra", K, 1) for sc, K in single], key=big_first))

# GeneNMF：元程序数 n_cluster 的范围与上面的 K 网格相同。
#   cansig 变体：种子 123（multiNMF 的默认种子，也就是 CanSig 实际用到的）以及 1、2
#   default 变体：GeneNMF 自己的默认参数，种子 123
with open(HERE / "genenmf.tsv", "w") as f:
    f.write("task\tscenario\tn_clusters\tseed\tvariant\n")
    i = 0
    for sc in CORE_K:
        ncl = ",".join(str(K) for K, _ in grid(sc))
        for seed, variant in ((123, "cansig"), (1, "cansig"), (2, "cansig"), (123, "default")):
            i += 1
            f.write(f"{i}\t{sc}\t{ncl}\t{seed}\t{variant}\n")
print(f"genenmf.tsv: {i} 个任务")
