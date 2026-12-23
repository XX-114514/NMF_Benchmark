"""
s11_formal_results.py —— 任务线 1（CanSig 数据）和 2（文献签名 6 个数据集 + 扰动数据）的正式结果表和图（2026-12-23）

用户 12-23："先打分，输出任务1和2的正式结果"。汇总和区间的做法是 Claude 定的，未经用户确认：
  - 主指标与已有报告相同：S_adj（within_noaxis，全部真值），Δk 0–2，先种子中位数，再对 Δk 平均，再对组合平均。
  - 区间：按"发现数据集"整组重抽 2000 次（同一数据集的几个签名集一起抽），95% 分位区间。
    另给配对差 = 该方法 − 同一组合里自有方法的平均（CanSig 数据 21 个；文献数据 20 个，没有 CoGAPS），去掉数据集难度的影响。没有做多重比较校正。
  - 扰动：r_cv（使用度视图、可检测真值）、已知程序检出率，沿用 g03 / g05 的长表，同样按场景重抽。
输出：reports/formal_20261223/{F1..F6}.tsv、fig1..fig3.png
"""
from pathlib import Path
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import sys; sys.path.insert(0, str(Path(__file__).resolve().parent)); from method_table import METHOD_ORDER as OWN
R = Path("<NMFBENCH_ROOT>"); O = R / "reports/formal_20261223"; O.mkdir(exist_ok=True)
rng = np.random.default_rng(0); NB = 2000


def load(base, truth="all", mode="within_noaxis"):
    a = pd.read_csv(base / ("T2_scores_by_method_combo_long.tsv" if truth == "all" else "T2_scores_evaluable_long.tsv"), sep="\t")
    a = a[a["mode"] == mode]; a = a[a.truth_set == "all"] if truth == "all" else a
    W = a.pivot(index="label", columns="combo", values="S_adj"); return W[~W.index.str.contains("seedcons|density")]


def boot(W, clusters):
    """W：方法 × 组合；clusters：每列属于哪个数据集。返回均值、区间、配对差、区间、排名区间。"""
    own = [m for m in OWN if m in W.index]; D = W - W.loc[own].mean(axis=0)
    cl = np.array(clusters); u = np.unique(cl); idx = [np.concatenate([np.flatnonzero(cl == c) for c in rng.choice(u, len(u))]) for _ in range(NB)]
    X, Y = W.to_numpy(float), D.to_numpy(float)
    bx = np.array([np.nanmean(X[:, i], axis=1) for i in idx]); by = np.array([np.nanmean(Y[:, i], axis=1) for i in idx])
    oi = [W.index.get_loc(m) for m in own]; rk = pd.DataFrame(bx[:, oi]).rank(axis=1, ascending=False).to_numpy()
    q = lambda b: np.nanquantile(b, [.025, .975], axis=0)
    r = pd.DataFrame(dict(S_adj=np.nanmean(X, axis=1), lo=q(bx)[0], hi=q(bx)[1], diff=np.nanmean(Y, axis=1), diff_lo=q(by)[0], diff_hi=q(by)[1], n_combo=W.notna().sum(axis=1)), index=W.index)
    r.loc[own, "rank"] = r.loc[own, "S_adj"].rank(ascending=False); r.loc[own, "rank_lo"], r.loc[own, "rank_hi"] = q(rk)
    return r.sort_values("S_adj", ascending=False)


C, X = load(R / "reports/nmf_scores/summary"), load(R / "ext_pilot/reports/nmf_scores/summary")
ds = lambda W: [c.split("|")[1] for c in W.columns]
F1, F2 = boot(C, ds(C)), boot(X, ds(X))
Ce, Xe = load(R / "reports/nmf_scores/summary", "ev"), load(R / "ext_pilot/reports/nmf_scores/summary", "ev")
Cw, Xw = load(R / "reports/nmf_scores/summary", mode="within"), load(R / "ext_pilot/reports/nmf_scores/summary", mode="within")
for F, e, w in ((F1, Ce, Cw), (F2, Xe, Xw)): F["S_adj_可评真值"] = e.mean(axis=1); F["S_adj_只匹配表达量"] = w.mean(axis=1)
def cansig(d):
    a = pd.concat([pd.read_csv(f, sep="\t").assign(combo=f.stem) for f in sorted(d.glob("*__*.tsv"))]); a = a[a.delta_k.isin([0, 1, 2])]
    a["label"] = np.where(a.source == "cansig", "CanSig:" + a.method, a.method); g = lambda x: x.groupby(["label", "combo", "delta_k"]).sc_code.median().groupby(["label", "combo"]).mean().groupby("label").mean()
    return g(a[a.extraction.isin(["specificity", "method_native"])]), g(a[a.extraction.isin(["raw", "method_native"])])
for F, d in ((F1, R / "reports/cansig_scores"), (F2, R / "ext_pilot/reports/cansig_scores")): F["CanSig得分_特异性"], F["CanSig得分_原始载荷"] = cansig(d)
F1.to_csv(O / "F1_cansig_methods.tsv", sep="\t"); F2.to_csv(O / "F2_literature_methods.tsv", sep="\t"); X.to_csv(O / "F2b_literature_by_combo.tsv", sep="\t")
own = [m for m in OWN if m in F1.index and m in F2.index]

# 每个数据集内的方法排名是否一致：两两 Spearman
P = pd.concat([C.loc[own], X.loc[own]], axis=1); P.columns = [("L1:" if i < C.shape[1] else "L2:") + c for i, c in enumerate(P.columns)]
PD = P.T.groupby([c.split("|")[0].split(":")[0] + ":" + c.split("|")[1] for c in P.columns]).mean().T            # 同一数据集的几个签名集先平均
S = PD.corr(method="spearman"); S.to_csv(O / "F3_dataset_rank_corr.tsv", sep="\t")
l = np.array([c[:2] for c in S.columns]); iu = np.triu_indices(len(S), 1); v = S.to_numpy()
blk = {n: np.mean([v[i, j] for i, j in zip(*iu) if {l[i], l[j]} == set(k)]) for n, k in (("CanSig 数据集之间", ("L1",)), ("文献数据集之间", ("L2",)), ("两批之间", ("L1", "L2")))}
F12 = boot(PD, list(PD.columns)); F12.to_csv(O / "F4_joint_16_datasets.tsv", sep="\t")
rho = F1.loc[own].S_adj.corr(F2.loc[own].S_adj, method="spearman"); print("两批方法均值的秩相关", round(rho, 3), blk)

# 扰动
A = pd.read_csv(R / "reports/perturb_detect/summary/A0_method_truth_long.tsv", sep="\t"); A = A[A.detectable]
K = pd.read_csv(R / "reports/known_program/_summary/detect_by_truth.tsv", sep="\t"); K = K[K.primary & K.evaluable]; ms = K.scenario.str.startswith(("jiang", "mixseq"))
G = pd.concat([pd.read_csv(f, sep="\t").assign(scenario=f.parent.name) for f in (R / "reports/perturb_scores").glob("*/scores_long.tsv")])
G = G[(G["view"] == "H") & (G["mode"] == "noaxis") & G.delta_k.between(0, 2)]; G = G.groupby(["method", "scenario", "delta_k"]).S_adj.median().groupby(["method", "scenario"]).mean().unstack()
pv = {"g01 时间剂量 S_adj": G}
for vg, w, n in (("使用度", "小K(3-5)", "r_cv 使用度 K3-5"), ("使用度", "大K(8-12)", "r_cv 使用度 K8-12"), ("签名", "小K(3-5)", "r_cv 签名 K3-5"), ("签名", "大K(8-12)", "r_cv 签名 K8-12")):
    a = A[(A.viewgroup == vg) & (A.window == w)]; pv[n] = a.pivot_table(index="method", columns="scenario", values="r_cv")
for n, k in (("已知程序检出率 单样本", K[~ms]), ("已知程序检出率 多细胞系", K[ms])):
    pv[n] = k.groupby(["method", "source", "scenario"]).p_detect.mean().groupby(["method", "scenario"]).mean().unstack()     # 来源先平均
rows = []
for n, W in pv.items():
    full = W.dropna(); full = full.loc[[m for m in full.index if m in own]]                                             # 只比场景齐全的方法
    b = boot(full, list(full.columns)); b.insert(0, "metric", n); rows.append(b.rename_axis("method").reset_index())
F5 = pd.concat(rows).drop(columns=["n_combo"]).rename(columns={"S_adj": "value"}); F5["n_scenarios"] = F5.metric.map({n: W.shape[1] for n, W in pv.items()}); F5.to_csv(O / "F5_perturbation_methods.tsv", sep="\t", index=False)
T = pd.DataFrame({"CanSig 数据": F1.S_adj, "文献数据": F2.S_adj}).loc[own]
for n in pv: T[n] = F5[F5.metric == n].set_index("method").value
T.to_csv(O / "F6_all_metrics.tsv", sep="\t"); RC = T.corr(method="spearman", min_periods=8); RC.to_csv(O / "F6_rank_corr.tsv", sep="\t")

# 排名相关对方法集合的敏感性
sets = {"全部方法": own, "去掉 log1pNMF": [m for m in own if "log1p" not in m], "再去掉 Spectra": [m for m in own if "log1p" not in m and m != "Spectra"], "再去掉 GeneNMF": [m for m in own if "log1p" not in m and m != "Spectra" and "GeneNMF" not in m]}
prs = [("CanSig 数据", c) for c in T.columns[1:]] + [("文献数据", c) for c in T.columns[2:]]; sr = []
for a_, b_ in prs:
    r = dict(a=a_, b=b_)
    for k, ms_ in sets.items(): t = T.loc[ms_, [a_, b_]].dropna(); r[k] = t.corr(method="spearman").iloc[0, 1]; r["n " + k] = len(t)
    sr.append(r)
F7 = pd.DataFrame(sr); F7.to_csv(O / "F7_rank_corr_sensitivity.tsv", sep="\t", index=False)

# 图（静态 PNG；单色点 + 区间，热图单色序列）
INK, MUT, GRID, BLUE = "#0b0b0b", "#6b6a66", "#e6e5e0", "#2a78d6"
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#c3c2b7", "text.color": INK, "ytick.color": INK, "xtick.color": MUT, "savefig.dpi": 200, "savefig.bbox": "tight", "figure.facecolor": "white"})
o = F12.loc[own].sort_values("S_adj").index
fig, ax = plt.subplots(1, 2, figsize=(10.5, 6), sharey=True, sharex=True)
for a, F, t in zip(ax, (F1, F2), ("CanSig data (10 datasets); bars = 95% interval", "Added literature data (6 datasets); bars = 95% interval")):
    y = np.arange(len(o)); f = F.loc[o]; a.axvline(0, color="#c3c2b7", lw=1); a.hlines(y, f.diff_lo, f.diff_hi, color=BLUE, lw=2, alpha=.45); a.plot(f["diff"], y, "o", ms=8, color=BLUE, mec="white", mew=1.5)
    a.set_yticks(y); a.set_yticklabels(o); a.set_title(t, loc="left", fontsize=10); a.set_xlabel("S_adj minus mean of our methods"); a.grid(axis="x", color=GRID, lw=.6); a.set_axisbelow(True); a.tick_params(length=0)
fig.tight_layout(); fig.savefig(O / "fig1_methods_vs_mean.png"); plt.close(fig)
from matplotlib.colors import LinearSegmentedColormap as L; cm = L.from_list("b", ["#f3f7fd", "#9ec5f4", "#2a78d6", "#0d366b"])
def heat(M, name, fs, w, h, fmt="{:.2f}", lab=None):
    fig, a = plt.subplots(figsize=(w, h)); Z = M.to_numpy(float); hi = np.nanmax(Z); lo = min(0, np.nanmin(Z)); im = a.imshow(Z, cmap=cm, vmin=lo, vmax=hi, aspect="auto")
    for i in range(Z.shape[0]):
        for j in range(Z.shape[1]):
            if np.isfinite(Z[i, j]): a.text(j, i, fmt.format(Z[i, j]), ha="center", va="center", fontsize=fs, color="white" if (Z[i, j] - lo) / (hi - lo) > .55 else INK)
    a.set_xticks(range(M.shape[1])); a.set_xticklabels(M.columns, rotation=35, ha="right"); a.set_yticks(range(len(M))); a.set_yticklabels(M.index); a.tick_params(length=0); [s.set_visible(False) for s in a.spines.values()]
    fig.colorbar(im, shrink=.6, label=lab); fig.savefig(O / name); plt.close(fig)
heat(X.loc[F2.loc[own].sort_values("S_adj", ascending=False).index].rename(columns=lambda c: c.split("|")[1] + (" (" + c.split("|")[0][5:7].upper() + ")" if c.startswith("gojo") else "")), "fig2_literature_heatmap.png", 7, 8.5, 6.5, lab="S_adj")
EN = {"CanSig 数据": "CanSig data", "文献数据": "Literature data", "g01 时间剂量 S_adj": "Dose/time S_adj", "r_cv 使用度 K3-5": "r_cv usage K3-5", "r_cv 使用度 K8-12": "r_cv usage K8-12", "r_cv 签名 K3-5": "r_cv signature K3-5", "r_cv 签名 K8-12": "r_cv signature K8-12", "已知程序检出率 单样本": "Known prog., single sample", "已知程序检出率 多细胞系": "Known prog., multi cell line"}
Rk = T.rank(ascending=False).rename(columns=EN).loc[T.rank(ascending=False).mean(axis=1).sort_values().index]
fig, a = plt.subplots(figsize=(9.5, 6.8)); Z = Rk.to_numpy(float); im = a.imshow(Z, cmap=cm.reversed(), vmin=1, vmax=21, aspect="auto")
for i in range(Z.shape[0]):
    for j in range(Z.shape[1]): a.text(j, i, "–" if np.isnan(Z[i, j]) else f"{Z[i, j]:.0f}", ha="center", va="center", fontsize=8, color=INK if np.isnan(Z[i, j]) or Z[i, j] > 9 else "white")
a.set_xticks(range(Rk.shape[1])); a.set_xticklabels(Rk.columns, rotation=35, ha="right"); a.set_yticks(range(len(Rk))); a.set_yticklabels(Rk.index); a.tick_params(length=0); [s.set_visible(False) for s in a.spines.values()]
fig.colorbar(im, shrink=.6, label="Rank within column (1 = best; – = not run on all scenarios)"); fig.savefig(O / "fig3_rank_overview.png"); plt.close(fig)
pd.set_option("display.width", 250, "display.max_columns", 30, "display.max_rows", 200)
for n, d in (("F1", F1), ("F2", F2), ("F2b", X), ("F4", F12), ("F6", T), ("F7", F7)): print("##", n); print(d.round(2).to_string())
