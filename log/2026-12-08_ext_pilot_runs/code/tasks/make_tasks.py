"""
make_tasks.py —— 生成 ext_pilot 的全部任务表（每行 = 场景 × 方法 × K × 种子）

用法：python3 tasks/make_tasks.py     （只把 data/inputs/ 下已经生成输入的场景写进任务表）

与第一批（cansig_pilot/tasks/make_tasks.py）的不同
  K：所有场景都跑 K = 2–12（第一批"扩展 K"的范围）。原因：这些数据集没有 CanSig 定好的"核心 K"，
     扰动类数据集的真值是处理条件而不是固定数目的签名。
  种子：多种子方法 3 个种子（第一批非主数据集的口径），单次方法种子 1。
  LIGER_iNMF、GeneNMF：只在多样本场景运行（input_info.json 里样本数 > 1）。
  CoGAPS：暂不提交（第一批的 CoGAPS 还占着 long 分区；单次 1–4 天）。任务表照常生成，留待以后提交。
以上取舍是 Claude 定的，未经用户确认。
"""
import json, pathlib
HERE = pathlib.Path(__file__).parent
INPUTS = HERE.parent / "data/inputs"
MULTISEED = ["sklearn_fro", "sklearn_kl", "sklearn_fro_varnorm", "RcppML", "cNMF", "LIGER_iNMF", "fastTopics_randinit", "log1pNMF_randinit", "scHPF"]
SINGLE_FAST = ["sklearn_fro_default", "sklearn_kl_default", "sklearn_fro_varnorm_default", "fastTopics", "log1pNMF", "log1pNMF_long"]
KS = range(2, 13)

info = {d.name: json.loads((d / "input_info.json").read_text()) for d in sorted(INPUTS.iterdir()) if (d / "input_info.json").exists()}
ncell = {sc: len((INPUTS / sc / "cells.txt").read_text().split()) for sc in info}
nsamp = {sc: len(set(l.split("\t")[1] for l in (INPUTS / sc / "cell_meta.tsv").read_text().splitlines()[1:])) for sc in info}
multi = [sc for sc in info if nsamp[sc] > 1]
print("场景（细胞数，样本数）：" + "；".join(f"{sc}（{ncell[sc]}，{nsamp[sc]}）" for sc in info))


def write(name, rows):
    with open(HERE / name, "w") as f:
        f.write("task\tscenario\tmethod\tK\tseed\n")
        for i, r in enumerate(rows, 1): f.write(f"{i}\t" + "\t".join(map(str, r)) + "\n")
    print(f"{name}: {len(rows)} 个任务")


fast = []
for sc in info:
    for K in KS:
        fast += [(sc, m, K, s) for m in MULTISEED for s in (1, 2, 3) if m != "LIGER_iNMF" or sc in multi]
        fast += [(sc, m, K, 1) for m in SINGLE_FAST]
fast.sort(key=lambda r: (r[1] not in ("log1pNMF_long", "cNMF", "log1pNMF_randinit"), -r[2]))
write("fast.tsv", fast)
big = lambda r: (-ncell[r[0]], -r[2])
single = [(sc, K) for sc in info for K in KS]
write("nmfpkg.tsv", sorted([(sc, m, K, 1) for sc, K in single for m in ("NMF_brunet", "NMF_nsNMF")], key=big))
write("spectra.tsv", sorted([(sc, "Spectra", K, 1) for sc, K in single], key=big))
write("cogaps.tsv", sorted([(sc, "CoGAPS", K, 1) for sc, K in single], key=big))
with open(HERE / "genenmf.tsv", "w") as f:
    f.write("task\tscenario\tn_clusters\tseed\tvariant\n"); i = 0
    for sc in multi:
        for seed, variant in ((123, "cansig"), (1, "cansig"), (2, "cansig"), (123, "default")):
            i += 1; f.write(f"{i}\t{sc}\t{','.join(map(str, KS))}\t{seed}\t{variant}\n")
print(f"genenmf.tsv: {i} 个任务")
