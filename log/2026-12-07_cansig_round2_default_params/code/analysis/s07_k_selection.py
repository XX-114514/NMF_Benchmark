"""
s07_k_selection.py —— 探索 K 的取值：在不看真值的前提下，各种"选 K 指标"随 K 怎么变

对一个场景里每个方法、每个 K（2–12，种子 1–3）计算：
  1. 种子稳定性：三个种子两两一一配对后相似度的中位数（相似度 = 特异性分数的 Pearson 相关，同 s04）；
  2. 共识轮廓系数：把 3 个种子的程序（L1 再 L2 归一）用 K-means 聚成 K 类的轮廓系数
     （cNMF 用类似的"稳定性"指标选 K）；
  3. 相对目标值：该方法在 K 下的目标函数值 ÷ 同一方法在 K = 2 时的值（各方法的目标函数不同，
     只在方法内部比较；越低说明拟合越好，"拐点"常被用来选 K）；
  4. 最小程序的使用度占比：使用度（按细胞归一）在所有细胞上的平均，取最小的一个程序 ——
     K 太大时常出现几乎没有细胞使用的"空"程序。
另外把 s05 算出的 CanSig 得分（有真值，仅作对照）并到同一张表里，看"无真值的选 K 指标"
与"真值得分"是否指向同一个 K。

用法：python -I s07_k_selection.py <场景>
输出：reports/k_selection/<场景>/k_metrics.tsv 和 k_curves.png
"""
import sys
import json
import itertools
import pathlib

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from sklearn.cluster import KMeans
from sklearn.metrics import silhouette_score
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams["axes.prop_cycle"] = plt.cycler(color=plt.cm.tab20.colors)   # 方法多，用 20 色避免重复
# 图内文字用英文：集群上的 matplotlib 无法正确回退到中文字体（会显示成方框）

ROOT = pathlib.Path("<NMFBENCH_ROOT>")
EPS = 1e-12
SEEDS = (1, 2, 3)


def specificity(W):
    Wn = W / W.sum(axis=0)
    return np.log2((Wn + EPS).div(Wn.mean(axis=1) + EPS, axis=0))


def similarity(A, B):
    a = (A - A.mean()) / A.std(ddof=0)
    b = (B - B.mean()) / B.std(ddof=0)
    return a.T.to_numpy() @ b.to_numpy() / len(a)


def main():
    scenario = sys.argv[1]
    root = ROOT / "runs" / scenario
    out = ROOT / "reports/k_selection" / scenario
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    for mdir in sorted(p for p in root.iterdir() if p.is_dir() and not p.name.endswith("_seedconsensus")
                       and not p.name.startswith("GeneNMF")):
        for K in range(2, 13):
            runs = {s: mdir / f"K{K}_s{s}" for s in SEEDS if (mdir / f"K{K}_s{s}" / "check.json").exists()}
            if not runs:
                continue
            Ws = {s: pd.read_csv(p / "W.tsv.gz", sep="\t", index_col=0) for s, p in runs.items()}
            info = json.loads((runs[min(runs)] / "run_info.json").read_text())
            H = pd.read_csv(runs[min(runs)] / "H.tsv.gz", sep="\t", index_col=0)
            U = H / H.sum(axis=0).replace(0, np.nan)
            row = dict(method=mdir.name, K=K, n_seeds=len(Ws), objective=info.get("objective"),
                       min_program_usage=float(U.mean(axis=1).min()))
            if len(Ws) >= 2:
                specs = {s: specificity(W) for s, W in Ws.items()}
                sims = []
                for a, b in itertools.combinations(sorted(specs), 2):
                    S = similarity(specs[a], specs[b])
                    r, c = linear_sum_assignment(-S)
                    sims += list(S[r, c])
                row["seed_stability"] = float(np.median(sims))
                if K >= 2:
                    allW = pd.concat([W / W.sum(axis=0) for W in Ws.values()], axis=1)
                    X = (allW / np.linalg.norm(allW, axis=0)).T.to_numpy()
                    lab = KMeans(n_clusters=K, n_init=20, random_state=0).fit_predict(X)
                    row["consensus_silhouette"] = float(silhouette_score(X, lab)) if len(set(lab)) > 1 else np.nan
            rows.append(row)
    df = pd.DataFrame(rows)
    # 相对目标值：除以同一方法 K = 2 时的值（目标值为 None 的方法跳过）
    df["objective"] = pd.to_numeric(df["objective"], errors="coerce")
    base = df[df.K == 2].set_index("method")["objective"]
    df["relative_objective"] = df.apply(lambda r: r.objective / base.get(r.method, np.nan), axis=1)

    # 并入 CanSig 得分（有真值，只作对照）：同一场景所有签名集的结果，取种子中位数
    for f in (ROOT / "reports/cansig_scores").glob(f"*__{scenario}.tsv"):
        sc = pd.read_csv(f, sep="\t")
        sc = sc[(sc.source == "ours") & (sc.extraction == "specificity")]
        med = sc.groupby(["method", "K"])["sc_code"].median().rename(f"cansig_{f.name.split('__')[0]}")
        df = df.merge(med.reset_index(), on=["method", "K"], how="left")
    df.to_csv(out / "k_metrics.tsv", sep="\t", index=False)

    # 作图：每个指标一行，每个方法一条线
    metrics = [c for c in ["seed_stability", "consensus_silhouette", "relative_objective", "min_program_usage"]
               + [c for c in df.columns if c.startswith("cansig_")] if c in df.columns]
    fig, axes = plt.subplots(len(metrics), 1, figsize=(9, 2.6 * len(metrics)), sharex=True)
    for ax, m in zip(np.atleast_1d(axes), metrics):
        for meth, g in df.groupby("method"):
            g = g.sort_values("K")
            ax.plot(g.K, g[m], marker="o", ms=3, lw=1, label=meth)
        ax.set_ylabel(m, fontsize=8)
        ax.grid(alpha=0.3)
    np.atleast_1d(axes)[0].legend(fontsize=6, ncol=4, loc="upper right")
    np.atleast_1d(axes)[-1].set_xlabel("K")
    fig.suptitle(f"{scenario}: K-selection metrics vs K", fontsize=10)
    fig.tight_layout()
    fig.savefig(out / "k_curves.png", dpi=150)
    print(f"[保存] {out}")


if __name__ == "__main__":
    main()
