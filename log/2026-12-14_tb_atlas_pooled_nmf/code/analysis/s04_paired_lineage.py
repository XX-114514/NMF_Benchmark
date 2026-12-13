"""
s04_paired_lineage.py —— 试算：同一样本里 T/NK 与 B/浆细胞的"共享活动程序"是否同起同落（12-13，探索用）

思路（Claude 提出，未经用户确认）：
  解离应激、样本处理、组织里的干扰素环境，作用于同一样本的所有细胞；细胞自身的程序（身份、分化状态）没有这种约束。
  所以对 T/NK 和 B 场景里同名的活动程序，按样本取平均使用度，跨样本算 Spearman：
    相关高 → 程序强度主要由样本 / 处理决定（可能是技术因素，也可能是真实的组织环境，需另行区分）；
    相关低 → 更像细胞自身的状态。
  这不是真值，只是一条可检验的解读线索；"样本层面高相关"不能单独证明是技术伪影。
用法：python -I analysis/s04_paired_lineage.py <方法> <K> [种子]
输出 reports/explore_truth/paired_lineage_<方法>_K<K>_s<种子>.tsv
"""
import sys
from pathlib import Path
import pandas as pd
from scipy.stats import spearmanr

ROOT = Path("<NMFBENCH_ROOT>/tb_atlas")
method, K = sys.argv[1], int(sys.argv[2]); seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
MIN_CELLS = 50   # 样本在两个区室里都至少有这么多细胞才纳入（Claude 定）
A = pd.read_csv(ROOT / "reports/explore_truth/program_annotation.tsv", sep="\t")

per_sample = {}
for sc in ["tnk_atlas", "bplasma_atlas"]:
    d = ROOT / "runs" / sc / method / f"K{K}_s{seed}"
    H = pd.read_csv(d / "H_cells_x_K.tsv.gz", sep="\t", index_col=0)
    H = H.div(H.sum(axis=1).replace(0, float("nan")), axis=0)          # 每个细胞的使用度归一为份额
    meta = pd.read_csv(ROOT / "data/inputs" / sc / "cell_meta.tsv", sep="\t", index_col=0, usecols=["cell", "sample"])
    H["sample"] = meta.loc[H.index, "sample"].values
    n = H.groupby("sample").size()
    m = H.groupby("sample").mean()
    lab = A[(A.scenario == sc) & (A.method == method) & (A.K == K) & (A.seed == seed)].set_index("program")["label"].fillna("")
    per_sample[sc] = (m, n, lab)

(mt, nt, lt), (mb, nb, lb) = per_sample["tnk_atlas"], per_sample["bplasma_atlas"]
keep = sorted(set(nt[nt >= MIN_CELLS].index) & set(nb[nb >= MIN_CELLS].index))
rows = []
for pt in mt.columns:
    for pb in mb.columns:
        if lt.get(pt, "") and lt.get(pt, "") == lb.get(pb, ""):
            r, p = spearmanr(mt.loc[keep, pt], mb.loc[keep, pb])
            rows.append(dict(label=lt[pt], tnk_program=pt, b_program=pb, n_samples=len(keep), spearman=round(r, 3), p=p))
# 对照：标签不同的程序对的相关分布
ctrl = []
for pt in mt.columns:
    for pb in mb.columns:
        if lt.get(pt, "") != lb.get(pb, ""):
            ctrl.append(spearmanr(mt.loc[keep, pt], mb.loc[keep, pb])[0])
out = pd.DataFrame(rows)
out.to_csv(ROOT / f"reports/explore_truth/paired_lineage_{method}_K{K}_s{seed}.tsv", sep="\t", index=False)
print(out.to_string(index=False))
s = pd.Series(ctrl)
print(f"对照（标签不同的程序对，{len(s)} 对）：Spearman 中位数 {s.median():.3f}，95% 分位 {s.quantile(0.95):.3f}；样本数 {len(keep)}")
