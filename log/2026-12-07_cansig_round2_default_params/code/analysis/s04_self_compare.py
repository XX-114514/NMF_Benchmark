"""
s04_self_compare.py —— 第一步：自行比对报告（不看 CanSig 的真值签名和分数）

对一个场景的所有运行，生成：
  1. 运行概况：状态、是否收敛、耗时；
  2. 每个程序的前 30 个基因（按特异性排序和按原始载荷排序各一份）；
  3. 跨方法一致性：在同一个 K、种子 1 下，所有方法所有程序两两之间的相似度热图；
  4. 跨种子稳定性：同一方法同一 K，种子 1 与种子 2、3 的程序一一配对后的相似度；
  5. 随 K 增加程序如何变化：K 到 K+1 时，每个新程序与上一级最相似的程序；
  6. 患者特异性：每个程序的使用度中，有多大比例的方差可以由样本（患者）解释（η²）；
  7. 与 Hallmark 基因集的重叠（只作参照，不作判定）。

关键定义（写在这里，方便核对）
------------------------------
- W 先按列做 L1 归一：W̃[:, k] = W[:, k] / sum_g W[g, k]。这样消除 NMF 固有的尺度不确定性
  （W D 与 D⁻¹ H 给出相同的 W H），不同方法的载荷才能放在一起比较。
- 特异性分数：spec[g, k] = log2( (W̃[g, k] + ε) / (mean_k' W̃[g, k'] + ε) )，ε = 1e-12。
  它衡量"这个基因在程序 k 中，比在该方法的其他程序中高多少"。按它排序可以避开所有程序
  共享的高表达基因（走查中发现，按原始载荷排序时这些基因会排在最前面）。
  注意：特异性依赖于同一方法内的其他程序，K 改变时同一个基因的特异性也会改变。
- 程序之间的相似度：两个程序特异性分数向量之间的 Pearson 相关
  （等价于在特异性空间里中心化后的余弦）。所有方法用同一组 4000 个基因，所以可以直接比较。
- 一一配对：用匈牙利算法最大化配对相似度之和（scipy.optimize.linear_sum_assignment）。
- η²（患者特异性）：先把每个细胞的使用度按细胞归一（各程序之和为 1），
  η² = 样本间平方和 / 总平方和。η² 接近 1 说明这个程序几乎只由"属于哪个患者"决定。

用法：python -I s04_self_compare.py <场景>
输出：<NMFBENCH_ROOT>/reports/self_compare/<场景>/
"""
import sys
import json
import pathlib

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from scipy.stats import hypergeom
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
# 图内文字用英文：集群上的 matplotlib 无法正确回退到中文字体

ROOT = pathlib.Path("<NMFBENCH_ROOT>")
HALLMARK = ROOT / "data/priors/msigdb_hallmark_human_2025.1.tsv"
EPS = 1e-12
TOP_N = 30
import sys, pathlib as _pl
sys.path.insert(0, str(_pl.Path(__file__).resolve().parent))   # python -I 不会自动加入脚本目录
from method_table import METHOD_ORDER
METHOD_ORDER = [m for m in METHOD_ORDER if not m.startswith("GeneNMF")]   # GeneNMF 没有 W、H，不参加这一步


# ---------------------------------------------------------------- 基本计算
def read_run(run_dir):
    W = pd.read_csv(run_dir / "W.tsv.gz", sep="\t", index_col=0)
    H = pd.read_csv(run_dir / "H.tsv.gz", sep="\t", index_col=0)
    info = json.loads((run_dir / "run_info.json").read_text())
    return W, H, info


def specificity(W):
    """W（基因 × K）→ 特异性分数（基因 × K）。定义见文件开头。"""
    Wn = W / W.sum(axis=0)
    return np.log2((Wn + EPS).div(Wn.mean(axis=1) + EPS, axis=0))


def similarity(specA, specB):
    """两组程序之间的相似度矩阵（Pearson 相关），行 = A 的程序，列 = B 的程序。"""
    a = (specA - specA.mean()) / specA.std(ddof=0)
    b = (specB - specB.mean()) / specB.std(ddof=0)
    return a.T.to_numpy() @ b.to_numpy() / len(a)


def matched_similarity(S):
    """一一配对后每对的相似度（匈牙利算法）。"""
    r, c = linear_sum_assignment(-S)
    return S[r, c]


def eta_squared(H, samples):
    """每个程序的 η²：使用度（按细胞归一后）中可由样本解释的方差比例。"""
    U = H / H.sum(axis=0).replace(0, np.nan)
    out = {}
    for p in U.index:
        u = U.loc[p].to_numpy()
        ok = np.isfinite(u)
        u, g = u[ok], samples[ok]
        total = ((u - u.mean()) ** 2).sum()
        between = sum(((u[g == s].mean() - u.mean()) ** 2) * (g == s).sum() for s in np.unique(g))
        out[p] = between / total if total > 0 else np.nan
    return out


def hallmark_best(top_genes, universe, sets):
    """前 30 个基因与每个 Hallmark 基因集的超几何检验，返回 P 值最小的一个（只作参照）。"""
    best = (None, 1.0, 0)
    U = set(universe)
    for name, genes in sets.items():
        g = genes & U
        k = len(set(top_genes) & g)
        if k < 2:
            continue
        p = hypergeom.sf(k - 1, len(U), len(g), len(top_genes))
        if p < best[1]:
            best = (name.replace("HALLMARK_", ""), p, k)
    return best


# ---------------------------------------------------------------- 主流程
def main():
    scenario = sys.argv[1]
    run_root = ROOT / "runs" / scenario
    out = ROOT / "reports/self_compare" / scenario
    out.mkdir(parents=True, exist_ok=True)
    meta = pd.read_csv(ROOT / "data/inputs" / scenario / "cell_meta.tsv", sep="\t", index_col=0)
    samples = meta["sample"].astype(str).to_numpy()
    hm = pd.read_csv(HALLMARK, sep="\t")
    hsets = {k: set(v) for k, v in hm.groupby("gs_name")["gene_symbol"]}

    # 读所有已完成的运行
    runs = {}
    for d in sorted(run_root.glob("*/K*_s*")):
        if (d / "check.json").exists() and (d / "H.tsv.gz").exists():   # 跨种子共识只有 W，不在此报告中
            method, tag = d.parent.name, d.name
            K, seed = int(tag.split("_s")[0][1:]), int(tag.split("_s")[1])
            runs[(method, K, seed)] = read_run(d)
    print(f"[读入] {scenario}：{len(runs)} 个已完成的运行")
    genes = next(iter(runs.values()))[0].index

    md = [f"# 自行比对报告：{scenario}\n",
          "> 第一步报告：只比较各方法之间的结果，**没有使用** CanSig 的真值签名或分数。定义见脚本 `s04_self_compare.py` 开头。\n"]

    # 1. 运行概况
    rows = []
    for (m, K, s), (W, H, info) in runs.items():
        rows.append(dict(method=m, K=K, seed=s, converged=info.get("converged"),
                         n_iter=info.get("n_iter"), seconds=info.get("seconds")))
    summary = pd.DataFrame(rows).sort_values(["method", "K", "seed"])
    summary.to_csv(out / "runs_summary.tsv", sep="\t", index=False)
    agg = summary.groupby("method").agg(n_runs=("K", "size"), median_seconds=("seconds", "median"),
                                        n_not_converged=("converged", lambda x: int((x == False).sum())))
    md += ["## 1. 运行概况\n", agg.reindex([m for m in METHOD_ORDER if m in agg.index]).to_markdown(), ""]

    # 2. 每个程序的前 30 个基因 + η² + Hallmark（种子 1）
    prog_rows = []
    for (m, K, s), (W, H, info) in runs.items():
        if s != 1:
            continue
        spec = specificity(W)
        eta = eta_squared(H, samples)
        for p in W.columns:
            top_spec = list(spec[p].sort_values(ascending=False).index[:TOP_N])
            top_raw = list(W[p].sort_values(ascending=False).index[:TOP_N])
            hb = hallmark_best(top_spec, genes, hsets)
            prog_rows.append(dict(method=m, K=K, program=p, eta2_sample=round(eta[p], 3),
                                  hallmark_best=hb[0], hallmark_p=hb[1], hallmark_overlap=hb[2],
                                  top30_specificity=",".join(top_spec), top30_raw=",".join(top_raw)))
    progs = pd.DataFrame(prog_rows).sort_values(["method", "K", "program"])
    progs.to_csv(out / "programs_top_genes.tsv", sep="\t", index=False)

    # 3. 跨方法一致性（每个 K，种子 1）
    md.append("## 2. 跨方法一致性（种子 1）\n")
    md.append("热图中每一格是两个程序特异性分数的 Pearson 相关；行、列都按方法分块。"
              "下表是每对方法之间一一配对后相似度的中位数。\n")
    for K in sorted({k for (_, k, _) in runs}):
        ms = [m for m in METHOD_ORDER if (m, K, 1) in runs]
        specs = {m: specificity(runs[(m, K, 1)][0]) for m in ms}
        big = pd.concat([specs[m].add_prefix(f"{m}:") for m in ms], axis=1)
        S = similarity(big, big)
        fig, ax = plt.subplots(figsize=(0.32 * S.shape[0] + 2, 0.32 * S.shape[0] + 1))
        im = ax.imshow(S, cmap="RdBu_r", vmin=-1, vmax=1)
        ax.set_xticks(range(len(big.columns))); ax.set_xticklabels(big.columns, rotation=90, fontsize=5)
        ax.set_yticks(range(len(big.columns))); ax.set_yticklabels(big.columns, fontsize=5)
        fig.colorbar(im, ax=ax, shrink=0.5); fig.tight_layout()
        fig.savefig(out / f"cross_method_K{K}.png", dpi=150); plt.close(fig)
        pair = pd.DataFrame(index=ms, columns=ms, dtype=float)
        for a in ms:
            for b in ms:
                pair.loc[a, b] = np.median(matched_similarity(similarity(specs[a], specs[b])))
        pair.round(2).to_csv(out / f"cross_method_median_K{K}.tsv", sep="\t")
        md += [f"### K = {K}\n", f"![](cross_method_K{K}.png)\n", pair.round(2).to_markdown(), ""]

    # 4. 跨种子稳定性
    stab = []
    for (m, K, s) in runs:
        if s == 1:
            for s2 in (2, 3):
                if (m, K, s2) in runs:
                    v = matched_similarity(similarity(specificity(runs[(m, K, 1)][0]), specificity(runs[(m, K, s2)][0])))
                    stab.append(dict(method=m, K=K, seed_pair=f"1-{s2}", median=np.median(v), min=v.min()))
    if stab:
        st = pd.DataFrame(stab)
        st.to_csv(out / "seed_stability.tsv", sep="\t", index=False)
        tab = st.groupby("method").agg(median_of_median=("median", "median"), worst_min=("min", "min")).round(3)
        md += ["## 3. 跨种子稳定性（种子 1 对 2、3，一一配对后的相似度）\n",
               "如果某方法的结果恰好为 1.000，要怀疑种子没有改变初始化（T/NK 预实验中出现过）。\n",
               tab.reindex([m for m in METHOD_ORDER if m in tab.index]).to_markdown(), ""]

    # 5. 随 K 的变化（种子 1）：K+1 的每个程序在 K 中最相似的程序
    lin = []
    for m in METHOD_ORDER:
        Ks = sorted(k for (mm, k, s) in runs if mm == m and s == 1)
        for K1, K2 in zip(Ks, Ks[1:]):
            S = similarity(specificity(runs[(m, K2, 1)][0]), specificity(runs[(m, K1, 1)][0]))
            for i, p in enumerate(runs[(m, K2, 1)][0].columns):
                j = int(np.argmax(S[i]))
                lin.append(dict(method=m, K_from=K1, K_to=K2, program_K_to=p,
                                closest_in_K_from=runs[(m, K1, 1)][0].columns[j], similarity=round(S[i, j], 3)))
    if lin:
        pd.DataFrame(lin).to_csv(out / "k_lineage.tsv", sep="\t", index=False)
        md += ["## 4. 随 K 的变化\n", "见 `k_lineage.tsv`：K → K+1 时，新程序在上一级中最相似的程序及相似度。"
               "两个新程序都指向同一个旧程序，提示发生了分裂。\n"]

    # 6. 患者特异性与 Hallmark
    eta_tab = progs.groupby("method")["eta2_sample"].agg(["median", "max",
                                                          lambda x: int((x > 0.5).sum())]).round(3)
    eta_tab.columns = ["η² 中位数", "η² 最大值", "η² > 0.5 的程序数"]
    md += ["## 5. 患者特异性（种子 1，所有 K）\n",
           "η² > 0.5 的程序主要由「属于哪个患者」决定，可能是患者特异（如拷贝数驱动）的程序。\n",
           eta_tab.reindex([m for m in METHOD_ORDER if m in eta_tab.index]).to_markdown(), "",
           "## 6. 每个程序的前 30 个基因\n",
           "见 `programs_top_genes.tsv`（每个程序：按特异性和按原始载荷各取前 30 个基因、η²、"
           "最相近的 Hallmark 基因集及重叠数）。Hallmark 只作参照，不作判定。\n"]

    (out / "report.md").write_text("\n".join(md) + "\n")
    print(f"[保存] {out / 'report.md'}")


if __name__ == "__main__":
    main()
