"""
s03c_make_tasks_batch2.py —— 第二批 6 个场景的任务表 tasks_batch2.tsv（与第一批相同的核心网格）

  GBM（Yuan、Couturier、Wang）：真值为 Neftel 的 4 / 6 个状态 → K = 4–8
  LUAD（Bischoff、Laughney）：真值为 Kim 的 3 个状态 → K = 3–5
  BRCA（Wu 2021）：真值为 Wu 的 4 / 6 个 → K = 4–8
快速方法 3 个种子，慢速方法 1 个种子；另加 sklearn_fro_long、cNMF_n100 各 3 个种子（与扩展实验一致）。
"""
import itertools
SCENARIO_K = {"yuan_brain": range(4, 9), "couturier_brain": range(4, 9), "wang_brain": range(4, 9),
              "bischoff_lung": range(3, 6), "laughney_lung": range(3, 6), "wu_breast": range(4, 9)}
FAST = ["sklearn_fro", "sklearn_kl", "sklearn_fro_varnorm", "RcppML", "fastTopics", "log1pNMF", "cNMF", "LIGER_iNMF",
        "sklearn_fro_long", "cNMF_n100"]
SLOW = ["NMF_brunet", "NMF_nsNMF", "CoGAPS"]
rows = []
for sc, Ks in SCENARIO_K.items():
    rows += [(sc, m, K, s) for m, K, s in itertools.product(FAST, Ks, (1, 2, 3))]
    rows += [(sc, m, K, 1) for m, K in itertools.product(SLOW, Ks)]
rows.sort(key=lambda r: (r[1] not in SLOW, r[0] != "wu_breast", -r[2]))
with open("tasks_batch2.tsv", "w") as f:
    f.write("task\tscenario\tmethod\tK\tseed\n")
    for i, r in enumerate(rows, 1):
        f.write(f"{i}\t{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\n")
print(f"共 {len(rows)} 个任务")
