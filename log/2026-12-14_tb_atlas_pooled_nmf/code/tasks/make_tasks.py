"""
make_tasks.py —— 生成任务表（每行 = 一次运行：场景 × 方法 × K × 种子）

用法：python3 tasks/make_tasks.py        （在 tb_atlas/ 目录下运行；输出 tasks/*.tsv）
      python3 tasks/make_tasks.py g30    只生成 g30 场景的任务表（不改动主场景的表，那些表在运行中的作业里还在用）
      python3 tasks/make_tasks.py dev    只生成 dev 场景（只用开发来源）的任务表
      python3 tasks/make_tasks.py g30s   只生成 g30s 场景（g30 + CanSig HVG 规则）的任务表

场景（2 个）：tnk_atlas（全量 T+NK）、bplasma_atlas（全量 B+浆细胞）。
  原计划的 bplasma_atlas_noIG（HVG 里去掉 IG 基因）取消：12,498 个共有基因里本来就没有任何 IG 基因，两个场景的输入完全相同。
K：4、6、8、10、12、15、20（没有"真值个数"可参照；CanSig 的扩展范围是 2–12，图谱的状态更多，所以加了 15 和 20）
种子：
  - 分钟级的随机初始化方法（sklearn_fro、sklearn_fro_varnorm、RcppML、LIGER_iNMF）：种子 1–3
  - 其余方法（单次要几小时，或默认初始化是确定性的）：只跑种子 1
方法：CanSig 第二轮"快速方法"表里的全部 15 个变体。缩减轨道（Spectra、NMF_brunet、NMF_nsNMF、CoGAPS）和 GeneNMF 这次不跑（用户 12-08 决定）。

任务表按资源需求分开，每张表对应 slurm/submit_runs.sh 里的一行：
  quick_<tnk|b>.tsv   分钟级方法
  slow_<tnk|b>.tsv    小时级方法（sklearn KL、fastTopics、log1pNMF、scHPF）
  cnmf_<tnk|b>.tsv    cNMF（100 次分解，用 8 个进程并行）
  long_b.tsv          log1pNMF_long（maxiter 1000，约为 log1pNMF 的 10 倍耗时），只有 B 场景。
                      tnk_atlas 上的 7 个先不提交：等 log1pNMF 的实测耗时出来，确认 10 倍后能在 48 小时内跑完再说（long_tnk_deferred.tsv）。
"""
import pathlib, sys

HERE = pathlib.Path(__file__).parent
SCENARIOS = ["tnk_atlas", "bplasma_atlas"]
KS = [4, 6, 8, 10, 12, 15, 20]
QUICK_MULTISEED = ["sklearn_fro", "sklearn_fro_varnorm", "RcppML", "LIGER_iNMF"]
QUICK_SINGLE = ["sklearn_fro_default", "sklearn_fro_varnorm_default"]
SLOW_SINGLE = ["sklearn_kl", "sklearn_kl_default", "fastTopics", "fastTopics_randinit", "log1pNMF", "log1pNMF_randinit", "scHPF"]


def write(name, rows):
    with open(HERE / name, "w") as f:
        f.write("task\tscenario\tmethod\tK\tseed\n")
        for i, r in enumerate(rows, 1):
            f.write(f"{i}\t" + "\t".join(map(str, r)) + "\n")
    print(f"{name}: {len(rows)} 个任务")


if sys.argv[1:] in (["g30"], ["dev"], ["g30s"]):
    V = sys.argv[1]  # dev（用户 12-14 "另跑一轮"）：只用 24 个开发来源，与 g30 同样拆表
    # g30 场景（用户 12-13：去掉 7 个缺 IG/TCR 恒定区的来源，候选基因 = 30 个来源共有的 13,779 个）。
    # 方法、K、种子与主场景完全相同（各 161 个任务）。按主场景实测的资源需求拆表：
    #   slow_*_g30  sklearn_kl、sklearn_kl_default、fastTopics_randinit、log1pNMF、log1pNMF_randinit（多线程）
    #   ft_*_g30    fastTopics（topicscore 初始化多线程会段错误，必须单线程）
    #   schpf_*_g30 scHPF（内存随 K 线性增长，每行单独按 K 申请内存）
    #   long_*_g30  log1pNMF_long
    for sc, tag in [(f"tnk_atlas_{V}", "tnk"), (f"bplasma_atlas_{V}", "b")]:
        quick = [(sc, m, K, s) for K in KS for m in QUICK_MULTISEED for s in (1, 2, 3)] + [(sc, m, K, 1) for K in KS for m in QUICK_SINGLE]
        write(f"quick_{tag}_{V}.tsv", sorted(quick, key=lambda r: r[2]))
        write(f"slow_{tag}_{V}.tsv", [(sc, m, K, 1) for K in KS for m in ["sklearn_kl", "sklearn_kl_default", "fastTopics_randinit", "log1pNMF", "log1pNMF_randinit"]])
        write(f"ft_{tag}_{V}.tsv", [(sc, "fastTopics", K, 1) for K in KS])
        write(f"schpf_{tag}_{V}.tsv", [(sc, "scHPF", K, 1) for K in KS])
        write(f"cnmf_{tag}_{V}.tsv", [(sc, "cNMF", K, 1) for K in KS])
        write(f"long_{tag}_{V}.tsv", [(sc, "log1pNMF_long", K, 1) for K in KS])
    sys.exit(0)

# 每个场景单独一张表（两个场景的细胞数差 3 倍，内存申请不同）。表内 K 小的先跑，尽早得到耗时数据。
TAG = {"tnk_atlas": "tnk", "bplasma_atlas": "b"}
for sc in SCENARIOS:
    quick = [(sc, m, K, s) for K in KS for m in QUICK_MULTISEED for s in (1, 2, 3)] + [(sc, m, K, 1) for K in KS for m in QUICK_SINGLE]
    write(f"quick_{TAG[sc]}.tsv", sorted(quick, key=lambda r: r[2]))
    write(f"slow_{TAG[sc]}.tsv", [(sc, m, K, 1) for K in KS for m in SLOW_SINGLE])
    write(f"cnmf_{TAG[sc]}.tsv", [(sc, "cNMF", K, 1) for K in KS])
write("long_b.tsv", [("bplasma_atlas", "log1pNMF_long", K, 1) for K in KS])
write("long_tnk.tsv", [("tnk_atlas", "log1pNMF_long", K, 1) for K in KS])   # 12-11 用户同意开跑（原名 long_tnk_deferred.tsv）
# 玩具场景：每个变体跑一次 K = 4，只用来检查代码能否走通
ALL = QUICK_MULTISEED + QUICK_SINGLE + SLOW_SINGLE + ["cNMF", "log1pNMF_long"]
write("toy.tsv", [("toy_tnk", m, 4, 1) for m in ALL])
