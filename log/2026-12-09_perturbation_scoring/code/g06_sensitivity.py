"""
g06_sensitivity.py —— 检查 g03 的结论是否依赖少数几个方法、是否在同一批真值上比较（2026-12-11）

【来源】推送前核对 g03 结论时补做，做法为 Claude 定，未经用户逐项确认。
 A10  秩相关的敏感性：从 15 个变体里去掉 log1pNMF（3 个）和 / 或 Spectra 后重算
 A11  覆盖不全的方法（NMF_brunet、NMF_nsNMF、LIGER、GeneNMF）：只在它有的那批可检测真值上，与其他方法比 r_cv 和基因重合
输入  reports/perturb_detect/summary/{A0_method_truth_long,A2_method_scores}.tsv（g03 的输出）
用法：python -I g06_sensitivity.py
"""
import pathlib

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

OUT = pathlib.Path("<NMFBENCH_ROOT>/reports/perturb_detect/summary")
SCOPE, N_PERM = "可检测真值", 4000
rng = np.random.default_rng(0)


def rho_p(x, y):
    r = spearmanr(x, y)[0]
    q = np.array([spearmanr(rng.permutation(x), y)[0] for _ in range(N_PERM)])
    return float(r), float((np.abs(q) >= abs(r) - 1e-9).mean())


A2 = pd.read_csv(OUT / "A2_method_scores.tsv", sep="\t")
A2 = A2[A2.scope == SCOPE]
P = pd.read_csv(OUT / "A0_method_truth_long.tsv", sep="\t")
P = P[P.detectable]
core = sorted(A2[(A2.n_truths == P.key.nunique()) & A2.新评分S_adj.notna()].method.unique())
assert len(core) == 15, core

log1p = [m for m in core if m.startswith("log1p")]
rows = []
for metric in ("r_cv", "ov_best_signed"):
    for w in ("小K(3-5)", "大K(8-12)"):
        for v in ("使用度", "签名"):
            s = A2[(A2.metric == metric) & (A2.window == w) & (A2["view"] == v) & A2.method.isin(core)].set_index("method")
            for name, drop in (("全部 15 个", []), ("去掉 log1pNMF", log1p), ("去掉 Spectra", ["Spectra"]),
                               ("去掉 log1pNMF 和 Spectra", log1p + ["Spectra"])):
                t = s.drop(drop)
                for c in ("CanSig原始得分", "新评分S_adj"):
                    r, p = rho_p(t[c].to_numpy(), t.score.to_numpy())
                    rows.append(dict(metric=metric, window=w, view=v, methods=name, n=len(t), cansig=c, spearman=r, p_perm=p))
pd.DataFrame(rows).to_csv(OUT / "A10_sensitivity.tsv", sep="\t", index=False, float_format="%.4f")

rows = []
for ex in ("NMF_brunet", "NMF_nsNMF", "LIGER_iNMF", "GeneNMF"):
    for v in ("使用度", "签名"):
        for w in ("小K(3-5)", "大K(8-12)"):
            x = P[(P.window == w) & (P.viewgroup == v) & (P.method != "PCA_ref")]
            for metric in ("r_cv", "ov_best_signed"):
                M = x.pivot(index="method", columns="key", values=metric)
                if ex not in M.index:
                    continue
                keys = M.columns[M.loc[ex].notna()]
                m = M[keys].dropna().T.groupby(lambda k: k.split("|")[0]).mean().T.mean(axis=1)      # 场景等权
                for k, val in m.items():
                    rows.append(dict(coverage_of=ex, view=v, window=w, metric=metric, n_truths=len(keys), method=k, score=val,
                                     rank=int(m.rank(ascending=False)[k]), n_methods=len(m)))
pd.DataFrame(rows).to_csv(OUT / "A11_same_truths.tsv", sep="\t", index=False, float_format="%.4f")
print("[完成]", OUT)
