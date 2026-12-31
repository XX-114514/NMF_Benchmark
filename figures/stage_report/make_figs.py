"""Figures for STAGE_REPORT.md. Usage: NMFBENCH_ROOT=<path> python make_figs.py <out_dir>
Reads the result tables under $NMFBENCH_ROOT/reports and tb_atlas/reports; writes PNGs and _fig_*.tsv."""
import os, glob, sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import spearmanr

R = os.environ.get("NMFBENCH_ROOT", "<NMFBENCH_ROOT>") + "/reports"
TB = os.environ.get("NMFBENCH_ROOT", "<NMFBENCH_ROOT>") + "/tb_atlas/reports/gene_space"
OUT = sys.argv[1]
os.makedirs(OUT, exist_ok=True)

TXT, TXT2, GRID = "#191919", "#666666", "#e6e6e6"
C = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
NEUTRAL = "#9c9c9c"
plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": "#bbbbbb",
    "axes.labelcolor": TXT, "xtick.color": TXT2, "ytick.color": TXT, "text.color": TXT,
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
    "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True,
    "savefig.dpi": 200, "savefig.bbox": "tight", "legend.frameon": False,
})

FAM = {  # family -> colour; method -> family
    "Non-NMF (CanSig integration + clustering)": NEUTRAL,
    "Per-sample NMF + meta-programs": C[0],
    "Frobenius loss": C[1],
    "KL / Poisson likelihood": C[2],
    "Log-scale / Bayesian": C[6],
    "Semi-supervised (prior gene sets)": C[4],
}
def family(m):
    if m.startswith("CanSig:"):
        return "Per-sample NMF + meta-programs" if "genenmf" in m else "Non-NMF (CanSig integration + clustering)"
    if m.startswith("GeneNMF"): return "Per-sample NMF + meta-programs"
    if m.startswith(("sklearn_fro", "RcppML", "cNMF", "LIGER")): return "Frobenius loss"
    if m.startswith(("sklearn_kl", "NMF_brunet", "NMF_nsNMF", "fastTopics", "scHPF")): return "KL / Poisson likelihood"
    if m.startswith(("log1pNMF", "CoGAPS")): return "Log-scale / Bayesian"
    if m.startswith("Spectra"): return "Semi-supervised (prior gene sets)"
    return "other"
NICE = {"CanSig:bbknn": "CanSig: BBKNN", "CanSig:scalop": "CanSig: scalop", "CanSig:scvi": "CanSig: scVI",
        "CanSig:harmony": "CanSig: Harmony", "CanSig:genenmf": "CanSig: GeneNMF (stored)",
        "CanSig:cca": "CanSig: CCA", "CanSig:unintegrated": "CanSig: unintegrated"}
nice = lambda m: NICE.get(m, m)

def fam_legend(ax, fams, loc="lower right"):
    from matplotlib.lines import Line2D
    h = [Line2D([], [], marker="o", ls="", ms=7, mfc=FAM[f], mec="white", label=f) for f in fams]
    ax.legend(handles=h, loc=loc, fontsize=8, handletextpad=0.3)

# ---------------- CanSig: per-method CanSig-formula score (dk 0-2, seed median, mean of combos)
rows = []
for f in glob.glob(f"{R}/cansig_scores/*.tsv"):
    d = pd.read_csv(f, sep="\t")
    d["combo"] = os.path.basename(f)[:-4]
    rows.append(d)
cs = pd.concat(rows)
cs = cs[cs.delta_k.between(0, 2)]
cs["label"] = np.where(cs.source == "ours", cs.method, "CanSig:" + cs.method.astype(str).str.lower())
def cansig_view(ext):
    d = cs[(cs.extraction == ext) | (cs.source != "ours") | (cs.extraction == "method_native")]
    g = d.groupby(["label", "combo", "delta_k"]).sc_code.median().reset_index()
    return g.groupby(["label", "combo"]).sc_code.mean().groupby("label").mean()
cs_spec, cs_raw = cansig_view("specificity"), cansig_view("raw")

t2 = pd.read_csv(f"{R}/nmf_scores/summary/T2_overall.tsv", sep="\t").set_index("label")
new = t2["S_adj within_noaxis"]
both = pd.DataFrame({"new": new, "cansig": cs_spec, "cansig_raw": cs_raw}).dropna(subset=["new"])
both = both.sort_values("new")
both.to_csv(f"{OUT}/_fig_cansig_scores.tsv", sep="\t")
print(both.round(3).to_string())

# Fig 1: ranked dot chart, two panels share method order
fig, axes = plt.subplots(1, 2, figsize=(9.5, 7.6), sharey=True, gridspec_kw={"wspace": 0.08})
y = np.arange(len(both))
cols = [FAM[family(m)] for m in both.index]
for ax, col, title in [(axes[0], "new", "New score  S_adj  (within-patient,\nexpression-matched null, generic axis removed)"),
                       (axes[1], "cansig", "CanSig score  (CanSig formula,\nspecificity-ranked top-50 genes)")]:
    v = both[col]
    ax.hlines(y, 0, v, color=GRID, lw=1.2, zorder=1)
    ax.scatter(v, y, s=46, c=cols, edgecolor="white", linewidth=1.2, zorder=3)
    for yi, vi in zip(y, v):
        if pd.notna(vi): ax.text(vi + 0.008, yi, f"{vi:.2f}", va="center", fontsize=7, color=TXT2)
    ax.set_title(title, fontsize=9, loc="left")
    ax.set_xlim(0, max(v.max() * 1.15, 0.3)); ax.grid(axis="y", visible=False)
axes[0].set_yticks(y); axes[0].set_yticklabels([nice(m) for m in both.index], fontsize=8)
from matplotlib.lines import Line2D
fig.legend(handles=[Line2D([], [], marker="o", ls="", ms=7, mfc=FAM[f], mec="white", label=f) for f in FAM], loc="lower center", ncol=3, fontsize=8, bbox_to_anchor=(0.5, -0.04))
rho = spearmanr(both.dropna()["new"], both.dropna()["cansig"]).correlation
fig.suptitle(f"CanSig data: 10 datasets / 16 dataset × truth-set combinations, Δk 0–2, seed median   (rank agreement ρ = {rho:.2f})",
             fontsize=9.5, x=0.02, ha="left", y=0.995)
fig.savefig(f"{OUT}/fig1_cansig_method_scores.png"); plt.close(fig)

# Fig 2: heatmap methods x combos
hm = pd.read_csv(f"{R}/nmf_scores/summary/T2_Sadj_within_noaxis_all.tsv", sep="\t").set_index("label")
hm = hm.drop(columns=[c for c in hm.columns if c == "平均"])
order = hm.mean(axis=1).sort_values(ascending=False).index
hm = hm.loc[order]
fig, ax = plt.subplots(figsize=(9.5, 7.8))
im = ax.imshow(hm.values, cmap=matplotlib.colors.LinearSegmentedColormap.from_list(
    "b", ["#f4f8fe", "#cce3fd", "#84b9f3", "#338ced", "#1b64be", "#0e3d7e"]), vmin=0, vmax=0.6, aspect="auto")
ax.set_xticks(range(hm.shape[1])); ax.set_xticklabels([c.replace("|", "\n") for c in hm.columns], fontsize=7, rotation=90)
ax.set_yticks(range(hm.shape[0])); ax.set_yticklabels([nice(m) for m in hm.index], fontsize=8)
ax.grid(False)
for s in ax.spines.values(): s.set_visible(False)
ax.set_xticks(np.arange(-.5, hm.shape[1]), minor=True); ax.set_yticks(np.arange(-.5, hm.shape[0]), minor=True)
ax.grid(which="minor", color="white", linewidth=1.5); ax.tick_params(which="minor", length=0)
cb = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.01); cb.set_label("S_adj (generic axis removed)", fontsize=8)
cb.outline.set_visible(False)
ax.set_title("Columns = truth set (e.g. neftel_4 = Neftel 4 states) | dataset.  Datasets differ more than methods do.",
             fontsize=9, loc="left")
fig.savefig(f"{OUT}/fig2_cansig_heatmap.png"); plt.close(fig)

# Fig 3: score vs delta k
t3 = pd.read_csv(f"{R}/nmf_scores/summary/T3_by_delta_k.tsv", sep="\t")
fig, ax = plt.subplots(figsize=(6.4, 3.4))
for col, lab, c in [("S within_noaxis", "raw score S", C[0]), ("mu0 within_noaxis", "random-gene-set null μ0", NEUTRAL),
                    ("S_adj within_noaxis", "S_adj = (S − μ0)/(1 − μ0)", C[1])]:
    ax.plot(t3.delta_k, t3[col], color=c, lw=2, marker="o", ms=4)
    ax.text(t3.delta_k.iloc[-1] + 0.2, t3[col].iloc[-1], lab, va="center", fontsize=8, color=TXT)
ax.axvspan(-0.3, 2.3, color="#eef4fc", zorder=0)
ax.text(1, ax.get_ylim()[1] * 0.97 if False else 0.02, "reported window\nΔk 0–2", ha="center", fontsize=7.5, color=TXT2)
ax.set_xlabel("Δk = K − number of published states"); ax.set_ylabel("score (all methods, mean)")
ax.set_xlim(t3.delta_k.min() - 0.5, t3.delta_k.max() + 5.5); ax.set_xticks(range(int(t3.delta_k.min()), int(t3.delta_k.max()) + 1)); ax.set_ylim(0, None)
ax.set_title("Scores keep rising with K, even after calibrating against the null", fontsize=9, loc="left")
fig.savefig(f"{OUT}/fig3_cansig_delta_k.png"); plt.close(fig)

# Fig 4: gene-extraction view (raw loading vs specificity), CanSig-formula score
ours = both.loc[[m for m in both.index if not m.startswith("CanSig:") and not m.startswith("GeneNMF") and m != "Spectra" or m == "Spectra"]]
ours = ours[~ours.index.str.startswith("GeneNMF")].dropna(subset=["cansig", "cansig_raw"])
ours = ours.assign(d=ours.cansig_raw - ours.cansig).sort_values("d")
fig, ax = plt.subplots(figsize=(7.2, 5.6))
yy = np.arange(len(ours))
ax.hlines(yy, ours[["cansig", "cansig_raw"]].min(axis=1), ours[["cansig", "cansig_raw"]].max(axis=1), color="#cccccc", lw=2)
ax.scatter(ours.cansig, yy, s=46, color=C[0], edgecolor="white", lw=1.2, zorder=3, label="top-50 genes by specificity")
ax.scatter(ours.cansig_raw, yy, s=46, color=C[1], edgecolor="white", lw=1.2, zorder=3, label="top-50 genes by raw loading")
ax.set_yticks(yy); ax.set_yticklabels(ours.index, fontsize=8); ax.grid(axis="y", visible=False)
ax.set_xlabel("CanSig score (Δk 0–2, seed median, mean of 16 combos)")
ax.legend(loc="upper center", bbox_to_anchor=(0.45, -0.1), ncol=2, fontsize=8)
ax.set_title("How genes are read off W changes the ranking.\nTop: methods with gene-scaled or log-scale inputs prefer raw loadings.",
             fontsize=9, loc="left")
fig.savefig(f"{OUT}/fig4_cansig_gene_extraction.png"); plt.close(fig)

# Fig 5: single run vs seed consensus
t7 = pd.read_csv(f"{R}/nmf_scores/summary/T7_consensus_and_seed_sd.tsv", sep="\t").set_index("base")
t7 = t7.dropna(subset=["跨种子共识"]).sort_values("跨种子共识")
fig, ax = plt.subplots(figsize=(6.4, 3.2))
yy = np.arange(len(t7))
ax.hlines(yy, t7["单次运行（种子中位数）"], t7["跨种子共识"], color="#cccccc", lw=2)
ax.scatter(t7["单次运行（种子中位数）"], yy, s=46, color=NEUTRAL, edgecolor="white", lw=1.2, zorder=3, label="single run (seed median)")
ax.scatter(t7["跨种子共识"], yy, s=46, color=C[0], edgecolor="white", lw=1.2, zorder=3, label="consensus across seeds")
ax.set_yticks(yy); ax.set_yticklabels(t7.index, fontsize=8); ax.grid(axis="y", visible=False)
ax.set_xlabel("new score S_adj (generic axis removed)"); ax.legend(loc="lower right", fontsize=8)
ax.set_title("Seed consensus adds 0.03–0.10 for most methods (log1pNMF is the exception)", fontsize=9, loc="left")
fig.savefig(f"{OUT}/fig5_cansig_consensus.png"); plt.close(fig)

# ---------------- Perturbation
# Fig 6: g01 design-truth score per method vs CanSig rank
g = []
for f in glob.glob(f"{R}/perturb_scores/*/scores_long.tsv"):
    d = pd.read_csv(f, sep="\t"); g.append(d)
g = pd.concat(g)
g = g[(g.view == "H") & (g["mode"] == "noaxis") & g.delta_k.between(0, 2)]
g01 = g.groupby(["method", "scenario", "delta_k"]).S_adj.median().groupby(["method", "scenario"]).mean().groupby("method").mean()
new_ev = t2["仅可评真值 S_adj within_noaxis"]
PLAIN15_ALL = ["sklearn_fro","sklearn_fro_default","sklearn_fro_varnorm","sklearn_fro_varnorm_default","sklearn_kl","sklearn_kl_default","cNMF","RcppML","fastTopics","fastTopics_randinit","log1pNMF","log1pNMF_randinit","log1pNMF_long","scHPF","Spectra"]
cmp = pd.DataFrame({"perturb": g01, "cansig": new_ev}).loc[PLAIN15_ALL].dropna()
print("g01", spearmanr(cmp.perturb, cmp.cansig))
cmp.to_csv(f"{OUT}/_fig_g01.tsv", sep="\t")

def scatter_cmp(ax, d, xcol, ycol, xlabel, ylabel, title, ref=None):
    for m, r in d.iterrows():
        ax.scatter(r[xcol], r[ycol], s=52, color=FAM[family(m)], edgecolor="white", lw=1.2, zorder=3)
    xr = d[xcol].max() - d[xcol].min(); yr = d[ycol].max() - d[ycol].min()
    ax.set_xlim(d[xcol].min() - 0.06 * xr, d[xcol].max() + 0.45 * xr)
    ax.set_ylim(d[ycol].min() - 0.08 * yr, d[ycol].max() + 0.08 * yr)
    placed = []
    for m, r in d.sort_values(ycol).iterrows():
        x0, y0 = r[xcol], r[ycol]; ly = y0; w = len(m) * 0.0105 * xr * 1.45
        for _ in range(60):
            clash = [p for p in placed if abs(p[1] - ly) < 0.045 * yr and (x0 < p[0] + p[2]) and (p[0] < x0 + w)]
            if not clash: break
            ly = max(p[1] for p in clash) + 0.046 * yr
        placed.append((x0, ly, w))
        ax.annotate(m, (x0, y0), xytext=(x0 + 0.012 * xr, ly), textcoords="data", fontsize=7, color=TXT2, va="center",
                    arrowprops=dict(arrowstyle="-", color="#cccccc", lw=0.6) if abs(ly - y0) > 0.03 * yr else None)
    rho = spearmanr(d[xcol], d[ycol]).correlation
    ax.set_xlabel(xlabel); ax.set_ylabel(ylabel)
    ax.set_title(f"{title}\nSpearman ρ = {rho:.2f} ({len(d)} methods)", fontsize=9, loc="left")
    if ref is not None:
        ax.axhline(ref, color=TXT2, lw=1, ls="--"); ax.text(ax.get_xlim()[1], ref, "PCA reference ", va="bottom", ha="right", fontsize=7, color=TXT2)

# g02 direct detection, large K usage r_cv
a2 = pd.read_csv(f"{R}/perturb_detect/summary/A2_method_scores.tsv", sep="\t")
a2 = a2[(a2.window == "大K(8-12)") & (a2.view == "使用度") & (a2.metric == "r_cv") & (a2.scope == "全部真值")].set_index("method")
pca = a2.loc["PCA_ref", "score"] if "PCA_ref" in a2.index else None
PLAIN15 = [m for m in a2.index if m not in ("PCA_ref", "LIGER_iNMF", "NMF_brunet", "NMF_nsNMF", "GeneNMF", "GeneNMF_default")]
g02 = pd.DataFrame({"perturb": a2.score, "cansig": new_ev}).loc[PLAIN15].dropna()
print("g02 n", len(g02), spearmanr(g02.perturb, g02.cansig))
g02.to_csv(f"{OUT}/_fig_g02.tsv", sep="\t")

fig, axes = plt.subplots(1, 2, figsize=(11, 4.8), gridspec_kw={"wspace": 0.28})
scatter_cmp(axes[0], cmp, "cansig", "perturb", "CanSig data: new score S_adj (evaluable truths)", "perturbation: S_adj vs design truth (g01)",
            "g01 · truth = dose / time / treatment labels\n(6 scenarios, Δk 0–2, the 15 plain variants)")
scatter_cmp(axes[1], g02, "cansig", "perturb", "CanSig data: new score S_adj (evaluable truths)", "perturbation: held-out detection r_cv (g02)",
            "g02 · held-out detection, usage view, K 8–12\n(11 scenarios, the 15 plain variants)", ref=pca)
fam_legend(axes[1], [f for f in FAM if f in {family(m) for m in g02.index}], loc="lower right")
fig.savefig(f"{OUT}/fig6_perturb_vs_cansig.png"); plt.close(fig)

# Fig 7: variance decomposition
a7 = pd.read_csv(f"{R}/perturb_detect/summary/A7_variance.tsv", sep="\t")
lab = {"真值（哪个扰动）": "which perturbation (truth)", "K": "K", "方法": "method"}
a7 = a7[a7.factor.isin(lab)].assign(f=lambda d: d.factor.map(lab))
fig, ax = plt.subplots(figsize=(6.4, 2.0))
yy = np.arange(len(a7))[::-1]
ax.barh(yy, a7.share * 100, color=[C[0], C[1], C[2]], height=0.55)
for yi, v in zip(yy, a7.share * 100): ax.text(v + 1, yi, f"{v:.1f}%", va="center", fontsize=8)
ax.set_yticks(yy); ax.set_yticklabels(a7.f); ax.set_xlim(0, 100); ax.set_xlabel("share of variance in held-out detection r_cv (%)")
ax.grid(axis="y", visible=False)
ax.set_title("What decides whether a perturbation is found (g02, all K)", fontsize=9, loc="left")
fig.savefig(f"{OUT}/fig7_perturb_variance.png"); plt.close(fig)
print(a7)

# Fig 8: known-program detection probability, single-sample, method x K band (mean over 3 truth sources)
kp = pd.read_csv(f"{R}/known_program/_summary/method_by_source_K_single.tsv", sep="\t")
kp = kp.groupby(["method", "kband"]).p_detect.mean().unstack()[["K2-4", "K5-8", "K9-12"]]
kp = kp.sort_values("K2-4", ascending=False)
kp.to_csv(f"{OUT}/_fig_known_single.tsv", sep="\t")
fig, ax = plt.subplots(figsize=(5.4, 6.0))
im = ax.imshow(kp.values, cmap=matplotlib.colors.LinearSegmentedColormap.from_list(
    "b", ["#f4f8fe", "#cce3fd", "#84b9f3", "#338ced", "#1b64be", "#0e3d7e"]), vmin=0, vmax=1, aspect="auto")
for i in range(kp.shape[0]):
    for j in range(kp.shape[1]):
        v = kp.values[i, j]
        if pd.notna(v): ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=7.5, color="white" if v > 0.55 else TXT)
ax.set_xticks(range(3)); ax.set_xticklabels(["K 2–4", "K 5–8", "K 9–12"]); ax.set_yticks(range(kp.shape[0]))
ax.set_yticklabels(kp.index, fontsize=8); ax.grid(False)
for s in ax.spines.values(): s.set_visible(False)
ax.set_xticks(np.arange(-.5, 3), minor=True); ax.set_yticks(np.arange(-.5, kp.shape[0]), minor=True)
ax.grid(which="minor", color="white", linewidth=1.5); ax.tick_params(which="minor", length=0)
ax.set_title("Known-program detection probability (g04)\nsingle-sample scenarios, mean of 3 truth sources",
             fontsize=9, loc="left")
fig.savefig(f"{OUT}/fig8_known_program_single.png"); plt.close(fig)

# Fig 9: multi-sample known-program detection
km = pd.read_csv(f"{R}/known_program/_summary/method_by_source_multi.tsv", sep="\t")
km = km.groupby("method").p_detect.mean().sort_values()
km.to_csv(f"{OUT}/_fig_known_multi.tsv", sep="\t")
fig, ax = plt.subplots(figsize=(6.0, 4.6))
yy = np.arange(len(km))
ax.barh(yy, km.values, color=[FAM[family(m)] for m in km.index], height=0.62)
for yi, v in zip(yy, km.values): ax.text(v + 0.01, yi, f"{v:.2f}", va="center", fontsize=7.5)
ax.set_yticks(yy); ax.set_yticklabels(km.index, fontsize=8); ax.set_xlim(0, 1.08); ax.grid(axis="y", visible=False)
ax.set_xlabel("detection probability (mean of truth sources, all K)")
fam_legend(ax, [f for f in FAM if f in {family(m) for m in km.index}])
ax.set_title("Multi-sample scenarios (MIX-Seq 24 cell lines, Jiang 2025 pathways)", fontsize=9, loc="left")
fig.savefig(f"{OUT}/fig9_known_program_multi.png"); plt.close(fig)

# ---------------- T/B gene space (plan section)
hv = pd.read_csv(f"{TB}/tnk_hvg_rules.tsv", sep="\t").set_index("rule")
sets = ["Proliferation", "NK", "Type17_MAIT", "IFN_ISG", "Treg", "Tfh_CXCL13_CD4", "High_abundance",
        "Myeloid_contam", "Epithelial_contam", "Stromal_contam"]
sets = [s for s in sets if s in hv.columns]
def frac(x):
    a, b = str(x).split("/"); return int(a) / int(b), x
cur = hv.loc["R0_U53_current", sets]; cs_rule = hv.loc["R2_seurat_bySample_U53", sets]
fig, ax = plt.subplots(figsize=(7.4, 4.0))
yy = np.arange(len(sets))[::-1]
for yi, s in zip(yy, sets):
    a, la = frac(cur[s]); b, lb = frac(cs_rule[s])
    ax.plot([a, b], [yi, yi], color="#cccccc", lw=2, zorder=1)
    ax.scatter(a, yi, s=46, color=NEUTRAL, edgecolor="white", lw=1.2, zorder=3)
    ax.scatter(b, yi, s=46, color=C[0] if "contam" not in s and s != "High_abundance" else C[7], edgecolor="white", lw=1.2, zorder=3)
    ax.text(1.04, yi, f"{la} → {lb}", va="center", fontsize=7.5, color=TXT2)
ax.set_yticks(yy); ax.set_yticklabels([s.replace("_", " ") for s in sets], fontsize=8)
ax.set_xlim(-0.03, 1.25); ax.set_xticks([0, .25, .5, .75, 1]); ax.grid(axis="y", visible=False)
ax.set_xlabel("fraction of reference-set genes inside the 4,000 input genes (T/NK)")
from matplotlib.lines import Line2D
ax.legend(handles=[Line2D([], [], marker="o", ls="", ms=7, mfc=NEUTRAL, mec="white", label="current rule (raw variance per source)"),
                   Line2D([], [], marker="o", ls="", ms=7, mfc=C[0], mec="white", label="CanSig rule (scanpy seurat, by sample): wanted sets"),
                   Line2D([], [], marker="o", ls="", ms=7, mfc=C[7], mec="white", label="CanSig rule: contamination / housekeeping sets")],
          loc="upper center", bbox_to_anchor=(0.45, -0.16), fontsize=7.5, ncol=1)
ax.set_title("T/NK atlas: the HVG rule decides which programs can exist in the input", fontsize=9, loc="left")
fig.savefig(f"{OUT}/fig10_tb_gene_space.png"); plt.close(fig)
print("done")
