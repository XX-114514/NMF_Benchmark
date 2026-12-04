"""
s03b_make_tasks_ext.py —— 扩展实验任务表 tasks_ext.tsv（第一批 4 个场景）

E1 种子一致性：快速方法在 K = k、k+1、k+2 上补跑种子 4–10（加上第一批的 1–3，共 10 个种子）
E2 K 的探索：K 扩到 2–12。快速方法每个 K 3 个种子；慢速方法（brunet、nsNMF、CoGAPS）只跑种子 1
E3 共识：cNMF_n100（100 次重复分解）在 K = k、k+1、k+2 上跑种子 1–3
   另外，"跨种子共识"（把 10 个种子的程序聚类取中位数）在分析阶段做，不需要额外运行
E4 迭代预算：sklearn_fro_long（max_iter = 5000）在 K = k、k+1、k+2 上跑种子 1–3
第一批已有的组合不重复。
"""
import itertools

CORE_K = {"neftel_smartseq2_brain": [4, 5, 6, 7, 8], "neftel_10x_brain": [4, 5, 6, 7, 8],
          "kim_lung": [3, 4, 5], "ji_skin": [3, 4, 5]}
ALL_K = list(range(2, 13))
FAST = ["sklearn_fro", "sklearn_kl", "sklearn_fro_varnorm", "RcppML", "fastTopics", "log1pNMF", "cNMF", "LIGER_iNMF"]
SLOW = ["NMF_brunet", "NMF_nsNMF", "CoGAPS"]

rows = set()
for sc, core in CORE_K.items():
    extra_K = [k for k in ALL_K if k not in core]
    for m, K, s in itertools.product(FAST, core, range(4, 11)):          # E1
        rows.add((sc, m, K, s))
    for m, K, s in itertools.product(FAST, extra_K, (1, 2, 3)):          # E2 快速
        rows.add((sc, m, K, s))
    for m, K in itertools.product(SLOW, extra_K):                        # E2 慢速
        rows.add((sc, m, K, 1))
    for m, K, s in itertools.product(["cNMF_n100", "sklearn_fro_long"], core, (1, 2, 3)):  # E3、E4
        rows.add((sc, m, K, s))
rows = sorted(rows, key=lambda r: (r[1] not in SLOW, -r[2], r))          # 慢速、大 K 的任务先开始
with open("tasks_ext.tsv", "w") as f:
    f.write("task\tscenario\tmethod\tK\tseed\n")
    for i, r in enumerate(rows, 1):
        f.write(f"{i}\t{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\n")
print(f"共 {len(rows)} 个任务；慢速 {sum(r[1] in SLOW for r in rows)} 个")
