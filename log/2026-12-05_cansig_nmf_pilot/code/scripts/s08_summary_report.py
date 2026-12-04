"""
s08_summary_report.py —— 汇总所有结果，生成总报告（Markdown + 图）

读入：
  reports/cansig_scores/*.tsv        （s05：CanSig 口径得分）
  reports/seed_consistency/*/        （s06：多种子一致性、跨种子共识）
  reports/k_selection/*/k_metrics.tsv（s07：选 K 指标）
  runs/*/*/K*_s*/run_info.json        （耗时、收敛）
输出：reports/summary/SUMMARY.md 和若干 PNG

图表
----
图 1  CanSig 式热图：行 = 方法，列 = 发现数据集 × Δk（0/1/2），格子 = 单细胞得分（CanSig-code 口径，
      我们的方法取种子中位数，签名按特异性提取）。每个签名集一张。与 CanSig 论文图 3A 的格式相同。
图 2  同上，bulk（TCGA）得分。
图 3  种子分布：Δk = 0 时每个方法 10 个种子的得分箱线图（看单次运行的随机性有多大）。
图 4  签名提取方式的影响：同一个运行用特异性排序和原始载荷排序取前 50 个基因，两种得分的散点图。
图 5  单次运行 vs 共识：每个方法的种子中位数、跨种子共识、cNMF（20 次）、cNMF_n100、density 0.1。
图 6  K 的影响：得分随 K（2–12）的变化。
图 7  运行时间：每个方法每次运行的耗时（对数坐标）。
"""
import json
import pathlib

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
plt.rcParams["axes.prop_cycle"] = plt.cycler(color=plt.cm.tab20.colors)   # 方法多，用 20 色避免重复
# 图内文字用英文：集群上的 matplotlib 无法正确回退到中文字体（会显示成方框）

ROOT = pathlib.Path("<PROJECT_ROOT>")
OUT = ROOT / "reports/summary"
OUT.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({"font.size": 8})

SC_ORDER = ["neftel_smartseq2_brain", "neftel_10x_brain", "yuan_brain", "couturier_brain", "wang_brain",
            "kim_lung", "bischoff_lung", "laughney_lung", "ji_skin", "wu_breast"]
SHORT = {"neftel_smartseq2_brain": "NeftelSS2", "neftel_10x_brain": "Neftel10x", "yuan_brain": "Yuan",
         "couturier_brain": "Couturier", "wang_brain": "Wang", "kim_lung": "Kim", "bischoff_lung": "Bischoff",
         "laughney_lung": "Laughney", "ji_skin": "Ji", "wu_breast": "Wu"}
OURS_MAIN = ["sklearn_fro", "sklearn_fro_long", "sklearn_kl", "sklearn_fro_varnorm", "cNMF", "cNMF_n100", "RcppML",
             "NMF_brunet", "NMF_nsNMF", "fastTopics", "log1pNMF", "CoGAPS", "LIGER_iNMF", "GeneNMF"]


def load_scores():
    fs = sorted((ROOT / "reports/cansig_scores").glob("*__*.tsv"))
    df = pd.concat([pd.read_csv(f, sep="\t").assign(sigset=f.name.split("__")[0]) for f in fs], ignore_index=True)
    # 方法标签：CanSig 的方法加前缀，避免与我们的同名
    df["label"] = np.where(df.source == "cansig", "CanSig:" + df.method, df.method)
    return df


def heatmap(df, sigset, value, fname, title, extraction="specificity"):
    """图 1/2：行 = 方法，列 = 数据集 × Δk。我们的方法按 extraction 提取签名（GeneNMF 为原生），种子中位数。"""
    d = df[(df.sigset == sigset) & (df.delta_k.isin([0, 1, 2]))]
    d = d[(d.source == "cansig") | (d.extraction.isin([extraction, "method_native"]))]
    d = d[~d.method.str.endswith("_density0.1")]
    tab = d.groupby(["label", "scenario", "delta_k"])[value].median().unstack(["scenario", "delta_k"])
    if tab.empty:
        return None
    cols = [c for sc in SC_ORDER for c in tab.columns if c[0] == sc]
    rows = [m for m in OURS_MAIN if m in tab.index] + sorted(r for r in tab.index if r not in OURS_MAIN)
    tab = tab.loc[rows, sorted(set(cols), key=cols.index)]
    fig, ax = plt.subplots(figsize=(0.45 * tab.shape[1] + 3, 0.28 * tab.shape[0] + 1.5))
    im = ax.imshow(tab.to_numpy(float), cmap="viridis", vmin=0, vmax=1, aspect="auto")
    ax.set_xticks(range(tab.shape[1]))
    ax.set_xticklabels([f"{SHORT.get(s, s)} dk={k}" for s, k in tab.columns], rotation=90)
    ax.set_yticks(range(tab.shape[0])); ax.set_yticklabels(tab.index)
    for i in range(tab.shape[0]):
        for j in range(tab.shape[1]):
            v = tab.iat[i, j]
            if np.isfinite(v):
                ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=5, color="w" if v < 0.5 else "k")
    fig.colorbar(im, ax=ax, shrink=0.6); ax.set_title(title)
    fig.tight_layout(); fig.savefig(OUT / fname, dpi=160); plt.close(fig)
    tab.round(3).to_csv(OUT / fname.replace(".png", ".tsv"), sep="\t")
    return tab


def main():
    df = load_scores()
    md = ["# CanSig 数据上的 NMF 探索性实验：总报告\n",
          "> 探索性实验，不是正式 benchmark：参数沿用 T/NK 工程预实验，未调参。所有得分按 CanSig 的代码计算"
          "（corrs.py + eval.get_score）。我们的方法默认取「特异性排序前 50 个基因」作为签名，并取种子中位数。"
          "真值签名本身由某些方法推导（Neftel：scalop；Ji：CCA；Kim：Monocle2；Wu：scalop 变体），存在循环论证。\n"]

    # 锚点
    a = df[df.source == "cansig"].dropna(subset=["sc_stored"])
    if len(a):
        d = (a.sc_code - a.sc_stored).abs(); db = (a.bulk_code - a.bulk_stored).abs()
        md += ["## 0. 锚点：用同一套代码重算 CanSig 自己的方法\n",
               f"- 单细胞得分：{len(a)} 条，与 CanSig 保存值的中位差 {d.median():.3f}，最大差 {d.max():.3f}"
               "（3CA 数据在 2025-02 有更新，预处理后的矩阵与 CanSig 当时不完全相同）；",
               f"- bulk 得分：中位差 {db.median():.4f}，最大差 {db.max():.4f}（bulk 数据直接取自 CanSig 的 Zenodo，应完全一致）。\n"]

    # 图 1、2
    md.append("## 1. CanSig 式得分热图（单细胞，CanSig-code 口径）\n")
    md.append("每个签名集两张图：上图为按特异性排序取前 50 个基因，下图为按原始载荷排序取前 50 个基因"
              "（CanSig 自己的方法和 GeneNMF 在两张图中相同）。\n")
    for s in sorted(df.sigset.unique()):
        a1 = heatmap(df, s, "sc_code", f"fig1_heatmap_sc_{s}.png", f"{s}: single-cell score, top-50 by specificity")
        heatmap(df, s, "sc_code", f"fig1b_heatmap_sc_raw_{s}.png", f"{s}: single-cell score, top-50 by raw loading", "raw")
        if a1 is not None:
            md.append(f"### {s}\n\n![](fig1_heatmap_sc_{s}.png)\n\n![](fig1b_heatmap_sc_raw_{s}.png)\n")
    md.append("## 2. bulk（TCGA）得分热图\n")
    for s in sorted(df.sigset.unique()):
        if "bulk_code" in df and df[df.sigset == s].bulk_code.notna().any():
            if heatmap(df, s, "bulk_code", f"fig2_heatmap_bulk_{s}.png", f"{s}: bulk (TCGA) score") is not None:
                md.append(f"### {s}\n\n![](fig2_heatmap_bulk_{s}.png)\n")

    # 图 3：种子分布（Δk = 0）
    md.append("## 3. 单次运行的随机性：Δk = 0 时各种子的得分分布\n")
    ours = df[(df.source == "ours") & (df.extraction.isin(["specificity", "method_native"])) & (df.delta_k == 0)
              & (~df.method.str.contains("seedconsensus|density"))]
    for (s, sc), g in ours.groupby(["sigset", "scenario"]):
        ms = [m for m in OURS_MAIN if m in g.method.unique()]
        fig, ax = plt.subplots(figsize=(0.55 * len(ms) + 2, 3))
        ax.boxplot([g[g.method == m].sc_code for m in ms], tick_labels=ms, showfliers=True)
        for i, m in enumerate(ms, 1):
            v = g[g.method == m].sc_code
            ax.scatter(np.full(len(v), i) + np.random.default_rng(0).uniform(-0.15, 0.15, len(v)), v, s=6, alpha=0.6)
        ax.set_ylim(0, 1); ax.set_ylabel("score"); ax.set_title(f"{s} | {sc} | delta_k = 0")
        plt.setp(ax.get_xticklabels(), rotation=60, ha="right"); fig.tight_layout()
        fn = f"fig3_seeds_{s}__{sc}.png"; fig.savefig(OUT / fn, dpi=160); plt.close(fig)
        md.append(f"![]({fn})\n")

    # 图 4：提取方式
    md.append("## 4. 签名提取方式的影响（特异性排序 vs 原始载荷排序）\n")
    p = df[(df.source == "ours") & df.extraction.isin(["specificity", "raw"])]
    w = p.pivot_table(index=["sigset", "scenario", "method", "K", "seed"], columns="extraction", values="sc_code").dropna()
    if len(w):
        fig, ax = plt.subplots(figsize=(4.5, 4.5))
        for m, g in w.groupby(level="method"):
            ax.scatter(g["raw"], g["specificity"], s=5, alpha=0.5, label=m)
        ax.plot([0, 1], [0, 1], "k--", lw=0.8); ax.set_xlabel("score: top-50 by raw loading"); ax.set_ylabel("score: top-50 by specificity")
        ax.legend(fontsize=5, markerscale=2); fig.tight_layout(); fig.savefig(OUT / "fig4_extraction.png", dpi=160); plt.close(fig)
        frac = (w["specificity"] > w["raw"]).groupby(level="method").mean().round(2)
        md += ["![](fig4_extraction.png)\n", "特异性排序得分高于原始载荷排序的运行比例：\n", frac.to_frame("比例").to_markdown(), ""]

    # 图 5：单次 vs 共识
    md.append("## 5. 单次运行与共识（Δk = 0，种子中位数）\n")
    c = df[(df.source == "ours") & (df.extraction == "specificity") & (df.delta_k == 0)]
    comp = c.groupby(["sigset", "scenario", "method"])["sc_code"].median().unstack("method")
    pairs = [(m, f"{m}_seedconsensus") for m in OURS_MAIN] + [("cNMF", "cNMF_density0.1"), ("cNMF", "cNMF_n100"),
                                                              ("cNMF_n100", "cNMF_n100_density0.1")]
    rows = []
    for a_, b_ in pairs:
        if a_ in comp and b_ in comp:
            for idx, r in comp[[a_, b_]].dropna().iterrows():
                rows.append(dict(sigset=idx[0], scenario=idx[1], single=a_, consensus=b_,
                                 score_single=r[a_], score_consensus=r[b_], diff=r[b_] - r[a_]))
    if rows:
        cc = pd.DataFrame(rows); cc.to_csv(OUT / "fig5_consensus.tsv", sep="\t", index=False)
        md += ["共识减单次（正值表示共识更好）：\n",
               cc.groupby(["single", "consensus"])["diff"].describe()[["count", "mean", "min", "max"]].round(3).to_markdown(), ""]

    # 图 6：K 的影响
    md.append("## 6. 得分随 K 的变化（K = 2–12，种子中位数）\n")
    k = df[(df.source == "ours") & (df.extraction.isin(["specificity", "method_native"]))
           & (~df.method.str.contains("seedconsensus|density"))]
    for (s, sc), g in k.groupby(["sigset", "scenario"]):
        fig, ax = plt.subplots(figsize=(6, 3.2))
        for m in [m for m in OURS_MAIN if m in g.method.unique()]:
            t = g[g.method == m].groupby("K").sc_code.median()
            ax.plot(t.index, t.values, marker="o", ms=3, lw=1, label=m)
        kk = int(g.K.iloc[0] - g.delta_k.iloc[0]); ax.axvline(kk, color="k", ls=":", lw=0.8)
        ax.set_xlabel("K"); ax.set_ylabel("score"); ax.set_ylim(0, 1); ax.set_title(f"{s} | {sc} (dotted line = number of ground-truth signatures)")
        ax.legend(fontsize=5, ncol=3); fig.tight_layout()
        fn = f"fig6_K_{s}__{sc}.png"; fig.savefig(OUT / fn, dpi=160); plt.close(fig)
        md.append(f"![]({fn})\n")

    # 图 7：运行时间
    rt = []
    for f in (ROOT / "runs").glob("*/*/K*_s*/run_info.json"):
        if "toy" in str(f) or "seedconsensus" in str(f):
            continue
        i = json.loads(f.read_text())
        rt.append(dict(scenario=f.parts[-4], method=f.parts[-3], seconds=i.get("seconds"), converged=i.get("converged")))
    rt = pd.DataFrame(rt).dropna(subset=["seconds"])
    if len(rt):
        ms = [m for m in OURS_MAIN if m in rt.method.unique()]
        fig, ax = plt.subplots(figsize=(0.55 * len(ms) + 2, 3))
        ax.boxplot([rt[rt.method == m].seconds for m in ms], tick_labels=ms); ax.set_yscale("log"); ax.set_ylabel("seconds (single core)")
        plt.setp(ax.get_xticklabels(), rotation=60, ha="right"); fig.tight_layout()
        fig.savefig(OUT / "fig7_runtime.png", dpi=160); plt.close(fig)
        conv = rt.groupby("method").agg(runs=("seconds", "size"), median_s=("seconds", "median"),
                                        not_converged=("converged", lambda x: int((x == False).sum())))
        md += ["## 7. 运行时间与收敛\n", "![](fig7_runtime.png)\n", conv.round(1).to_markdown(), ""]

    # 附：种子一致性与 K 选择
    md.append("## 8. 种子一致性与选 K 指标\n")
    for f in sorted((ROOT / "reports/seed_consistency").glob("*/seed_summary.tsv")):
        t = pd.read_csv(f, sep="\t")
        if len(t):
            md += [f"### {f.parent.name}：种子一致性（10 个种子）\n",
                   t.pivot_table(index="method", columns="K", values="median_similarity").round(2).to_markdown(), ""]
    for f in sorted((ROOT / "reports/k_selection").glob("*/k_curves.png")):
        md.append(f"### {f.parent.name}：选 K 指标\n\n![](../k_selection/{f.parent.name}/k_curves.png)\n")

    (OUT / "SUMMARY.md").write_text("\n".join(md) + "\n")
    print(f"[保存] {OUT / 'SUMMARY.md'}")


if __name__ == "__main__":
    main()
