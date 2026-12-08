"""
s06_seed_consensus.py —— 多种子一致性，以及"跨种子共识"程序

对一个场景里每个方法、每个 K（只看有 ≥ 5 个种子的组合）：

1. 种子一致性
   - 任意两个种子之间，把程序一一配对（匈牙利算法），记录每对的相似度（特异性分数的 Pearson 相关，定义同 s04）；
   - 汇总：所有种子对的配对相似度中位数、最小值；
   - "可复现程序比例"：种子 1 的每个程序，在其余种子中有多少比例能找到相似度 ≥ 0.8 的配对；
     ≥ 80% 的种子都能找到，就算"可复现"。（0.8 是本探索中的设定，不是校准过的阈值）

2. 跨种子共识（模仿 cNMF 的做法，但作用于任意方法的多次独立运行）
   - 把所有种子的程序（W 先按列 L1 归一，再按 L2 归一）放在一起，用 K-means 聚成 K 类；
   - 每类取各基因的中位数，作为共识程序；
   - 记录轮廓系数（silhouette）：越接近 1，说明不同种子的程序越清楚地聚成 K 组；
   - 共识程序保存在 runs/<场景>/<方法>_seedconsensus/K<k>_s0/W.tsv.gz，
     格式与普通运行相同（只有 W，没有 H），s05 会自动把它当作一个"方法"来打分。

用法：python -I s06_seed_consensus.py <场景>
输出：reports/seed_consistency/<场景>/seed_pairs.tsv、seed_summary.tsv、consensus_summary.tsv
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

ROOT = pathlib.Path("<NMFBENCH_ROOT>")
EPS = 1e-12
MIN_SEEDS = 5
REPRO_SIM, REPRO_FRAC = 0.8, 0.8


def specificity(W):
    Wn = W / W.sum(axis=0)
    return np.log2((Wn + EPS).div(Wn.mean(axis=1) + EPS, axis=0))


def similarity(A, B):
    a = (A - A.mean()) / A.std(ddof=0)
    b = (B - B.mean()) / B.std(ddof=0)
    return a.T.to_numpy() @ b.to_numpy() / len(a)


def main():
    scenario = sys.argv[1]
    run_root = ROOT / "runs" / scenario
    out = ROOT / "reports/seed_consistency" / scenario
    out.mkdir(parents=True, exist_ok=True)

    # 收集：(方法, K) → {种子: W}
    groups = {}
    for d in sorted(run_root.glob("*/K*_s*")):
        if d.parent.name.endswith("_seedconsensus") or not (d / "check.json").exists():
            continue
        K, seed = int(d.name.split("_s")[0][1:]), int(d.name.split("_s")[1])
        groups.setdefault((d.parent.name, K), {})[seed] = d
    pair_rows, sum_rows, cons_rows = [], [], []

    for (method, K), seeds in sorted(groups.items()):
        if len(seeds) < MIN_SEEDS:
            continue
        Ws = {s: pd.read_csv(p / "W.tsv.gz", sep="\t", index_col=0) for s, p in sorted(seeds.items())}
        specs = {s: specificity(W) for s, W in Ws.items()}

        # 1) 两两种子的配对相似度
        sims = []
        for s1, s2 in itertools.combinations(sorted(Ws), 2):
            S = similarity(specs[s1], specs[s2])
            r, c = linear_sum_assignment(-S)
            for v in S[r, c]:
                pair_rows.append(dict(method=method, K=K, seed_a=s1, seed_b=s2, similarity=v))
                sims.append(v)
        # 可复现程序比例（以最小的种子为参照）
        ref = min(Ws)
        n_rep = 0
        for p in specs[ref].columns:
            hits = [similarity(specs[ref][[p]], specs[s]).max() >= REPRO_SIM for s in Ws if s != ref]
            n_rep += np.mean(hits) >= REPRO_FRAC
        sum_rows.append(dict(method=method, K=K, n_seeds=len(Ws), median_similarity=np.median(sims),
                             min_similarity=np.min(sims), reproducible_fraction=n_rep / K))

        # 2) 跨种子共识
        allW = pd.concat([W / W.sum(axis=0) for W in Ws.values()], axis=1)          # 基因 × (种子数·K)
        X = (allW / np.linalg.norm(allW, axis=0)).T.to_numpy()                         # 每行一个程序，L2 归一
        km = KMeans(n_clusters=K, n_init=50, random_state=0).fit(X)
        sil = silhouette_score(X, km.labels_) if K > 1 else np.nan
        Wc = pd.DataFrame({f"P{k + 1}": np.median(allW.to_numpy()[:, km.labels_ == k], axis=1) for k in range(K)},
                          index=allW.index)
        cdir = run_root / f"{method}_seedconsensus" / f"K{K}_s0"
        cdir.mkdir(parents=True, exist_ok=True)
        Wc.to_csv(cdir / "W.tsv.gz", sep="\t")
        info = dict(method=f"{method}_seedconsensus", scenario=scenario, K=K, seed=0, n_seeds=len(Ws),
                    rule="L1 归一 → L2 归一 → K-means(K, n_init=50) → 每类取中位数", silhouette=sil,
                    cluster_sizes=np.bincount(km.labels_, minlength=K).tolist(), note="只有 W，没有 H")
        (cdir / "run_info.json").write_text(json.dumps(info, indent=2, ensure_ascii=False))
        (cdir / "check.json").write_text(json.dumps({"ok": True, "problems": [], "W_only": True}))
        cons_rows.append(dict(method=method, K=K, n_seeds=len(Ws), silhouette=sil,
                              min_cluster_size=int(np.bincount(km.labels_).min()), expected_cluster_size=len(Ws)))
        print(f"[{method} K={K}] {len(Ws)} 个种子；配对相似度中位数 {np.median(sims):.3f}；共识轮廓系数 {sil:.3f}")

    pd.DataFrame(pair_rows).to_csv(out / "seed_pairs.tsv", sep="\t", index=False)
    pd.DataFrame(sum_rows).to_csv(out / "seed_summary.tsv", sep="\t", index=False)
    pd.DataFrame(cons_rows).to_csv(out / "consensus_summary.tsv", sep="\t", index=False)
    print(f"[保存] {out}")


if __name__ == "__main__":
    main()
