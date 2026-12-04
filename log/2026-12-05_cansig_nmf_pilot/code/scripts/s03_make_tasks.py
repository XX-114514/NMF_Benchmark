"""
s03_make_tasks.py —— 生成第一批正式任务表 tasks_batch1.tsv（每行 = 一个 方法 × 场景 × K × 种子）

K 的取值：沿用 CanSig 的做法，取 k、k+1、k+2（k = 真值签名数）。
  Neftel（GBM）有 4 个和 6 个两套真值签名 → K = 4, 5, 6, 7, 8（与 CanSig 结果目录中的 4–8 一致）
  Kim（LUAD）、Ji（cSCC）各有 3 个真值签名 → K = 3, 4, 5
种子：快速方法每个 K 跑 3 个种子；慢速方法（brunet、nsNMF、CoGAPS）只跑种子 1（沿用 T/NK 预实验的做法）。
"""
import itertools

SCENARIO_K = {
    "neftel_smartseq2_brain": [4, 5, 6, 7, 8],
    "neftel_10x_brain":       [4, 5, 6, 7, 8],
    "kim_lung":               [3, 4, 5],
    "ji_skin":                [3, 4, 5],
}
FAST = ["sklearn_fro", "sklearn_kl", "sklearn_fro_varnorm", "RcppML", "fastTopics", "log1pNMF", "cNMF", "LIGER_iNMF"]
SLOW = ["NMF_brunet", "NMF_nsNMF", "CoGAPS"]

rows = []
for scenario, Ks in SCENARIO_K.items():
    for method, K in itertools.product(FAST, Ks):
        rows += [(scenario, method, K, s) for s in (1, 2, 3)]
    for method, K in itertools.product(SLOW, Ks):
        rows.append((scenario, method, K, 1))
# 慢速任务排在前面，先开始跑
rows.sort(key=lambda r: (r[1] not in SLOW,))
with open("tasks_batch1.tsv", "w") as f:
    f.write("task\tscenario\tmethod\tK\tseed\n")
    for i, (sc, m, K, s) in enumerate(rows, 1):
        f.write(f"{i}\t{sc}\t{m}\t{K}\t{s}\n")
print(f"共 {len(rows)} 个任务（快速 {sum(r[1] in FAST for r in rows)}，慢速 {sum(r[1] in SLOW for r in rows)}）")
