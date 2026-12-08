"""
d01_scoring_diagnostics.py —— 检查 CanSig 评分方法本身：它的每个环节对 NMF 的结果意味着什么

对一个"签名集 × 数据集"（打分数据集 = 发现数据集）在 K = 真值签名数、种子 1 上做 5 项检查：
  A 真值的结构：真值签名之间的相关、每个真值签名有多少方差来自患者（η²）；
  B 签名转换的损失：一个程序的使用度 H_k，与"它的前 50 个基因的 score_genes 分数"的 Spearman 相关；
  C 换评分对象：同一个 CanSig 公式，分别用 前 50 基因（特异性 / 原始载荷）和 NMF 自己的 H 来算；
  D 换相关的范围：全部细胞合并算（CanSig 的做法）对 每个患者内部算再对患者等权平均；
  E 零分布：K 个随机 50 基因集的得分（K = k 和 K = 12 各 20 次）。
另外报告不带惩罚项、用全局最优一对一匹配（匈牙利算法）的平均相关，看惩罚项和贪心匹配的影响。

用法：python -I d01_scoring_diagnostics.py <签名集> <场景>
输出：reports/scoring_diagnostics/<签名集>__<场景>__{truth,programs,scores,null}.tsv
"""
import sys, json, pathlib, importlib.util
import numpy as np, pandas as pd
from scipy.optimize import linear_sum_assignment

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import s05_cansig_score as s05

ROOT = s05.ROOT
METHODS = ["sklearn_fro", "sklearn_fro_varnorm", "sklearn_kl", "RcppML", "cNMF", "NMF_brunet", "fastTopics",
           "log1pNMF", "scHPF", "LIGER_iNMF", "Spectra"]
MIN_CELLS = 50      # 患者内相关：细胞数少于它的患者不参加


def eta2(x, groups):
    """x 的方差中能被分组（患者）解释的比例。"""
    g = pd.Series(x).groupby(np.asarray(groups))
    return float((g.size() * (g.mean() - np.mean(x)) ** 2).sum() / ((x - np.mean(x)) ** 2).sum())


def corr_pooled(A, B):
    """A、B：细胞 × 列。返回 A 列 × B 列 的 Spearman 相关（全部细胞合并）。"""
    r = pd.concat([A, B], axis=1).rank()
    c = np.corrcoef(r.to_numpy().T)
    return pd.DataFrame(c[:A.shape[1], A.shape[1]:], index=A.columns, columns=B.columns)


def corr_within(A, B, sample):
    """每个患者内部各算一次 Spearman，再对患者等权平均。"""
    mats = [corr_pooled(A[sample == s], B[sample == s]).fillna(0.0)
            for s in sample.unique() if (sample == s).sum() >= MIN_CELLS]
    return sum(mats) / len(mats)


def cansig_score(evalm, gt_gt, gt_x):
    """套用 CanSig 的 get_score：需要 [真值 + 发现] 的方阵，这里只填它用到的两块。"""
    gts, xs = list(gt_gt.index), list(gt_x.columns)
    full = pd.DataFrame(0.0, index=gts + xs, columns=gts + xs)
    full.loc[gts, gts] = gt_gt.values
    full.loc[xs, gts] = gt_x.T.values
    full.loc[gts, xs] = gt_x.values
    return float(evalm.get_score(full, gts, xs))


def hungarian_mean(gt_x):
    """不带惩罚项、全局最优一对一匹配后的平均相关（负值记 0）。"""
    c = gt_x.clip(lower=0).to_numpy()
    i, j = linear_sum_assignment(-c)
    return float(c[i, j].sum() / c.shape[0])


def main():
    set_name, scenario = sys.argv[1], sys.argv[2]
    cfg = s05.SIGNATURE_SETS[set_name]
    assert cfg["scoring"] == scenario, "这个脚本要求发现数据集就是打分数据集（H 和打分用同一批细胞）"
    corrs = s05.load_module("cansig_corrs", s05.CANSIG / "corrs.py")
    evalm = s05.load_module("cansig_eval", s05.CANSIG / "eval.py")
    out = ROOT / "reports/scoring_diagnostics"; out.mkdir(parents=True, exist_ok=True)
    tag = f"{set_name}__{scenario}"
    k = cfg["k"]
    gt = pd.read_csv(s05.ZENODO / cfg["annotation"])
    adata = corrs.get_adata(ROOT / "data/preprocessed" / f"{scenario}.h5ad")
    cells = (ROOT / "data/inputs" / scenario / "cells.txt").read_text().split()
    meta = pd.read_csv(ROOT / "data/inputs" / scenario / "cell_meta.tsv", sep="\t", index_col=0)
    adata = adata[cells].copy()
    sample = meta.loc[cells, "sample"].astype(str)
    gt_names = corrs.score_signature(adata, gt)
    G = adata.obs[gt_names].copy()
    base_cols = list(adata.obs.columns)

    # ---- A 真值的结构
    gg_pool, gg_within = corr_pooled(G, G), corr_within(G, G, sample)
    truth = pd.DataFrame({
        "eta2_sample": {g: eta2(G[g].to_numpy(), sample) for g in gt_names},
        "max_corr_other_truth_pooled": {g: gg_pool.loc[g].drop(g).max() for g in gt_names},
        "max_corr_other_truth_within": {g: gg_within.loc[g].drop(g).max() for g in gt_names},
        "n_genes_in_data": {g: len(adata.var_names.intersection(gt[g].dropna())) for g in gt_names}})
    truth.to_csv(out / f"{tag}__truth.tsv", sep="\t")

    def sig_scores(sigs):
        adata.obs = adata.obs[base_cols]
        names = corrs.score_signature(adata, sigs)
        return adata.obs[names].copy()

    prog_rows, score_rows = [], []
    for m in METHODS:
        d = ROOT / "runs" / scenario / m / f"K{k}_s1"
        if not (d / "check.json").exists():
            continue
        W = pd.read_csv(d / "W.tsv.gz", sep="\t", index_col=0)
        H = pd.read_csv(d / "H.tsv.gz", sep="\t", index_col=0).T.loc[cells]      # 细胞 × K
        views = {"top50_specificity": sig_scores(s05.nmf_signatures(W, "specificity")),
                 "top50_raw": sig_scores(s05.nmf_signatures(W, "raw")),
                 "native_H": H,
                 "native_H_proportion": H.div(H.sum(axis=1) + 1e-12, axis=0)}
        # ---- B 签名转换的损失
        for how in ("top50_specificity", "top50_raw"):
            S = views[how]
            for i, p in enumerate(H.columns):
                if f"Sig. {i + 1}" in S:
                    r = corr_pooled(H[[p]], S[[f"Sig. {i + 1}"]]).iloc[0, 0]
                    prog_rows.append(dict(method=m, program=p, extraction=how, rho_H_vs_signature_score=r,
                                          eta2_H=eta2(H[p].to_numpy(), sample)))
        # ---- C、D 换评分对象、换相关范围
        for view, X in views.items():
            for scope, gx, ggm in (("pooled", corr_pooled(G, X), gg_pool), ("within_patient", corr_within(G, X, sample), gg_within)):
                score_rows.append(dict(method=m, view=view, scope=scope, cansig_code=cansig_score(evalm, ggm, gx),
                                       hungarian_no_penalty=hungarian_mean(gx),
                                       mean_best_per_truth=float(gx.clip(lower=0).max(axis=1).mean())))
    pd.DataFrame(prog_rows).to_csv(out / f"{tag}__programs.tsv", sep="\t", index=False)
    pd.DataFrame(score_rows).to_csv(out / f"{tag}__scores.tsv", sep="\t", index=False)

    # ---- E 零分布：随机基因集（从 4000 个 HVG 里随机取 50 个）
    genes = (ROOT / "data/inputs" / scenario / "genes.txt").read_text().split()
    rng = np.random.default_rng(0)
    null_rows = []
    for K in (k, k + 2, 12):
        for rep in range(20):
            sigs = pd.DataFrame({f"Sig. {i + 1}": rng.choice(genes, 50, replace=False) for i in range(K)})
            X = sig_scores(sigs)
            for scope, gx, ggm in (("pooled", corr_pooled(G, X), gg_pool), ("within_patient", corr_within(G, X, sample), gg_within)):
                null_rows.append(dict(K=K, rep=rep, scope=scope, cansig_code=cansig_score(evalm, ggm, gx),
                                      hungarian_no_penalty=hungarian_mean(gx)))
    pd.DataFrame(null_rows).to_csv(out / f"{tag}__null.tsv", sep="\t", index=False)
    print("[完成]", tag)


if __name__ == "__main__":
    main()
