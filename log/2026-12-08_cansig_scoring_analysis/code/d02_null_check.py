"""
d02_null_check.py —— 检查"按表达量匹配的随机基因集"零分布为什么偏高（试算发现 Wu 的 z 约为 −8）

假设：随机基因集的打分彼此高度相关（共享一条"通用轴"，如检出基因数），真值打分也带着这条轴，
      所以任何一个随机基因集都能和真值有 0.2 以上的相关；而特异性高的 NMF 程序不带这条轴。
检查的量（都是患者内 Spearman）：
  1 随机基因集之间的平均相关（匹配表达量 / 不匹配）
  2 真值与"通用轴"（全部匹配随机集打分的平均）、与检出基因数的相关
  3 在患者内把通用轴回归掉之后，真值与随机基因集的相关（偏相关）还剩多少
  4 各方法 K=k 的程序（S-spec）与通用轴的相关，以及回归掉通用轴后的原始得分 S 和 μ0

用法：python -I d02_null_check.py <签名集> <场景>
输出：reports/scoring_v2_trial/<签名集>__<场景>/null_check_{summary,truth,methods}.tsv
"""
import sys, pathlib
import numpy as np, pandas as pd
from scipy.stats import rankdata

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parent))
import nmf_scoring as ns
import s05_cansig_score as s05

ROOT = s05.ROOT
N_RANDOM, N_BINS, SIG_SIZE, N_DRAWS = 400, 25, 50, 1000


def residual_ranks(X, g, sample):
    """每个患者内：X 各列和 g 都转成秩，再把 g 的线性影响回归掉。细胞数不足的患者填 NaN。"""
    out = np.full(X.shape, np.nan)
    for s in np.unique(sample):
        idx = sample == s
        if idx.sum() < ns.MIN_CELLS:
            continue
        R = np.apply_along_axis(rankdata, 0, X[idx]); R = R - R.mean(axis=0)
        r = rankdata(g[idx]); r = r - r.mean()
        out[idx] = R - np.outer(r, R.T @ r / (r @ r))
    return out


def pearson_within(A, B, sample):
    """患者内 Pearson（用于已经是秩残差的矩阵），对患者等权平均。"""
    mats = []
    for s in np.unique(sample):
        idx = sample == s
        if idx.sum() < ns.MIN_CELLS or np.isnan(A[idx]).any():
            continue
        a = A[idx] - A[idx].mean(axis=0); b = B[idx] - B[idx].mean(axis=0)
        a /= np.linalg.norm(a, axis=0) + 1e-12; b /= np.linalg.norm(b, axis=0) + 1e-12
        mats.append(a.T @ b)
    return np.mean(mats, axis=0)


def main():
    set_name, scenario = sys.argv[1], sys.argv[2]
    cfg = s05.SIGNATURE_SETS[set_name]; k = cfg["k"]
    out = ROOT / "reports/scoring_v2_trial" / f"{set_name}__{scenario}"
    corrs = s05.load_module("cansig_corrs", s05.CANSIG / "corrs.py")
    inp = ROOT / "data/inputs" / scenario
    cells = (inp / "cells.txt").read_text().split(); genes = (inp / "genes.txt").read_text().split()
    sample = pd.read_csv(inp / "cell_meta.tsv", sep="\t", index_col=0).loc[cells, "sample"].astype(str).to_numpy()
    adata = corrs.get_adata(ROOT / "data/preprocessed" / f"{scenario}.h5ad")[cells].copy()
    base_cols = list(adata.obs.columns)

    def activity(sigs):
        adata.obs = adata.obs[base_cols]
        names = corrs.score_signature(adata, sigs)
        return adata.obs[names].to_numpy(dtype=float), names

    gt = pd.read_csv(s05.ZENODO / cfg["annotation"])
    G, gt_names = activity(gt)
    n_detected = np.asarray((adata.X > 0).sum(axis=1)).ravel().astype(float)

    # 随机基因集：匹配（各表达量档的基因数与真值签名一致）和不匹配（4000 基因里均匀抽）
    mean_expr = np.asarray(adata[:, genes].X.mean(axis=0)).ravel()
    gene_bin = pd.Series(pd.qcut(pd.Series(mean_expr).rank(method="first"), N_BINS, labels=False).to_numpy(), index=genes)
    tb = np.concatenate([gene_bin.reindex(gt[c].dropna().values[:SIG_SIZE]).dropna().to_numpy() for c in gt.columns]).astype(int)
    q = np.bincount(tb, minlength=N_BINS).astype(float); q /= q.sum()
    by_bin = [gene_bin.index[gene_bin == b].to_numpy() for b in range(N_BINS)]
    rng = np.random.default_rng(0)
    matched = pd.DataFrame({f"M{i}": pd.Series(np.concatenate([rng.choice(by_bin[b], size=min(n, len(by_bin[b])), replace=False)
                            for b, n in enumerate(rng.multinomial(SIG_SIZE, q)) if n > 0])[:SIG_SIZE]) for i in range(N_RANDOM)})
    uniform = pd.DataFrame({f"U{i}": rng.choice(genes, size=SIG_SIZE, replace=False) for i in range(N_RANDOM)})
    Zm = np.column_stack([activity(matched.iloc[:, i:i + 200])[0] for i in range(0, N_RANDOM, 200)])
    Zu = np.column_stack([activity(uniform.iloc[:, i:i + 200])[0] for i in range(0, N_RANDOM, 200)])
    axis = Zm.mean(axis=1)                                   # 通用轴

    def offdiag_mean(M):
        return (M.sum() - np.trace(M)) / (M.size - len(M))

    def mu0(R, K):
        return ns.null_distribution(R, K, N_DRAWS, np.random.default_rng(K))[0].mean()

    Gres, Zres = residual_ranks(G, axis, sample), residual_ranks(Zm, axis, sample)
    R_m = ns.spearman_within(G, Zm, sample)[0]; R_u = ns.spearman_within(G, Zu, sample)[0]
    R_res = pearson_within(Gres, Zres, sample)
    summ = {
        "signature_bin_mean": float((q * np.arange(N_BINS)).sum()),          # 真值基因的平均表达量档（0–24，均匀时为 12）
        "rand_rand_within_matched": offdiag_mean(ns.spearman_within(Zm[:, :200], Zm[:, :200], sample)[0]),
        "rand_rand_within_uniform": offdiag_mean(ns.spearman_within(Zu[:, :200], Zu[:, :200], sample)[0]),
        "axis_vs_n_detected_within": ns.spearman_within(axis[:, None], n_detected[:, None], sample)[0][0, 0],
        "mu0_matched_K=k": mu0(R_m, k), "mu0_uniform_K=k": mu0(R_u, k), "mu0_matched_axis_removed_K=k": mu0(R_res, k),
    }
    pd.Series(summ).round(3).to_csv(out / "null_check_summary.tsv", sep="\t", header=["value"])
    tr = pd.DataFrame({
        "truth_vs_axis_within": ns.spearman_within(G, axis[:, None], sample)[0][:, 0],
        "truth_vs_n_detected_within": ns.spearman_within(G, n_detected[:, None], sample)[0][:, 0],
        "truth_vs_matched_random_mean": R_m.mean(axis=1), "truth_vs_uniform_random_mean": R_u.mean(axis=1),
        "truth_vs_matched_random_mean_axis_removed": R_res.mean(axis=1)}, index=gt_names)
    tr.round(3).to_csv(out / "null_check_truth.tsv", sep="\t")

    # 各方法 K=k 的程序
    rows = []
    for mdir in sorted(p for p in (ROOT / "runs" / scenario).iterdir() if p.is_dir() and "seedconsensus" not in p.name):
        if mdir.name.startswith("GeneNMF"):
            f = mdir / "seed123" / f"n{k}" / "metasigs.csv"
            if not f.exists():
                continue
            A, _ = activity(pd.read_csv(f).dropna(axis=1, how="all"))
        else:
            d = mdir / f"K{k}_s1"
            if not (d / "check.json").exists():
                continue
            A, _ = activity(s05.nmf_signatures(pd.read_csv(d / "W.tsv.gz", sep="\t", index_col=0), "specificity"))
        S = ns.match(ns.spearman_within(G, A, sample)[0])[0]
        S_res = ns.match(pearson_within(Gres, residual_ranks(A, axis, sample), sample))[0]
        pa = ns.spearman_within(A, axis[:, None], sample)[0][:, 0]
        Kp = min(max(A.shape[1], 2), 12)
        m0, m0r = mu0(R_m, Kp), mu0(R_res, Kp)
        rows.append(dict(method=mdir.name, n_programs=A.shape[1], program_vs_axis_mean=pa.mean(), program_vs_axis_max=pa.max(),
                         S=S, mu0=m0, S_adj=(S - m0) / (1 - m0), S_axis_removed=S_res, mu0_axis_removed=m0r,
                         S_adj_axis_removed=(S_res - m0r) / (1 - m0r)))
    pd.DataFrame(rows).round(3).to_csv(out / "null_check_methods.tsv", sep="\t", index=False)
    print(pd.Series(summ).round(3).to_string()); print(tr.round(3).to_string()); print(pd.DataFrame(rows).round(3).to_string())


if __name__ == "__main__":
    main()
