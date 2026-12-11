"""
s10_nmf_score_report.py —— 汇总 s09（适配 NMF 的评分）的结果

读入：reports/nmf_scores/<签名集>__<发现场景>/{truth_screening,null,scores_long,per_truth,per_program}.tsv
      reports/cansig_scores/*.tsv（s05 的 CanSig 得分，用来对比方法排序）
输出：reports/nmf_scores/summary/ 下的表（tsv）、一张热图和 SUMMARY.md

汇总口径（除非表里另写）：
  - 每个方法用它的主视图：有 W 的方法 = S-spec；GeneNMF 和 CanSig 的锚点方法 = S-native。
  - Δk = 0、1、2（K = 真值个数 k 到 k+2）；同一方法多个种子先取中位数，再对三个 Δk 取平均。
  - 两种基线并列：within（匹配表达量）、within_noaxis（匹配表达量并去掉通用轴）；pooled（CanSig 式合并相关）作对照。
  - 失败类别一律用 within_noaxis。
  - 不含跨种子共识（*_seedconsensus）和 cNMF_density0.1，它们单列在表 T7。
"""
import pathlib
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from method_table import METHOD_ORDER, GROUP

ROOT = pathlib.Path("<NMFBENCH_ROOT>")
IN = ROOT / "reports/nmf_scores"
OUT = IN / "summary"
OUT.mkdir(parents=True, exist_ok=True)
MODES = ["within", "within_noaxis", "pooled"]
CATS = ["恢复", "拆分", "冗余", "被合并", "弱命中", "漏检"]
SHORT = {"neftel_smartseq2_brain": "NeftelSS2", "neftel_10x_brain": "Neftel10x", "yuan_brain": "Yuan",
         "couturier_brain": "Couturier", "wang_brain": "Wang", "kim_lung": "Kim", "bischoff_lung": "Bischoff",
         "laughney_lung": "Laughney", "ji_skin": "Ji", "wu_breast": "Wu"}


def read(name):
    fs = sorted(IN.glob(f"*__*/{name}.tsv"))
    return pd.concat([pd.read_csv(f, sep="\t").assign(sigset=f.parent.name.split("__")[0], combo_dir=f.parent.name) for f in fs],
                     ignore_index=True)


def label(df):
    df["label"] = np.where(df.source == "cansig", "CanSig:" + df.method, df.method)
    df["combo"] = df.sigset + "|" + df.scenario.map(SHORT)
    return df


def primary(df):
    """每个方法只留主视图。"""
    native = df.method.str.startswith("GeneNMF") | (df.source == "cansig")
    return df[(native & (df.view == "S-native")) | (~native & (df.view == "S-spec"))]


def main_methods(df):
    return df[~df.method.str.contains("seedconsensus|density0.1")]


def md(df, digits=2):
    return df.round(digits).to_markdown()


def main():
    scr = pd.concat([pd.read_csv(f, sep="\t", index_col=0).rename_axis("truth").reset_index().assign(combo_dir=f.parent.name)
                     for f in sorted(IN.glob("*__*/truth_screening.tsv"))], ignore_index=True)
    scr["sigset"] = scr.combo_dir.str.split("__").str[0]
    sc = label(read("scores_long")); pt = label(read("per_truth")); pp = label(read("per_program"))
    lines = ["# 适配 NMF 的评分（v1.3）汇总", "",
             "> 本文件由 `analysis/s10_nmf_score_report.py` 自动生成。评分设定最初都是 Claude 的建议值；",
             "> 用户 2026-12-08 决定：同时报告两种基线，筛查和冗余按 Claude 推荐的做；同日同意补做筛查（v1.3 加信度下限 0.5，数值为 Claude 选定）。详见 `docs/NMF适配评分计划.md` 第 10、12 节。", ""]

    # ---- T1 真值筛查（同一个签名集在各发现场景下是同一份打分数据，结果相同，取第一份）
    t1 = scr.drop_duplicates(["sigset", "truth"]).set_index(["sigset", "truth"])[
        ["n_genes_available", "eta2_patient", "corr_with_axis_within", "coherence_noaxis", "coherence_threshold", "reliability", "reliability_tier",
         "max_corr_other_truth_noaxis", "most_similar_truth", "note_patient_dominated", "note_few_genes", "flag_redundant_pair", "evaluable"]]
    t1.to_csv(OUT / "T1_truth_screening.tsv", sep="\t")
    lines += ["## T1 真值筛查", "",
              "`evaluable` = 患者内一致性（coherence_noaxis）超过随机基因集的 95% 分位数（coherence_threshold），并且信度（reliability = 2r/(1+r)）≥ 0.5。η² 和基因数只是标注。", "",
              md(t1.reset_index().set_index("sigset"), 2), ""]

    # ---- T2 方法 × 组合：S_adj（两种基线 + 合并对照）
    d = main_methods(primary(sc)); d = d[d.delta_k.isin([0, 1, 2])]
    agg = (d.groupby(["label", "combo", "mode", "truth_set", "delta_k"])[["S", "mu0", "S_adj"]].median()
            .groupby(["label", "combo", "mode", "truth_set"]).mean().reset_index())
    agg.to_csv(OUT / "T2_scores_by_method_combo_long.tsv", sep="\t", index=False)
    order = [m for m in METHOD_ORDER if m in set(agg.label)] + sorted(x for x in set(agg.label) if x.startswith("CanSig:"))
    wide = {}
    for mode in MODES:
        w = agg[(agg["mode"] == mode) & (agg.truth_set == "all")].pivot(index="label", columns="combo", values="S_adj").reindex(order)
        w["平均"] = w.mean(axis=1)
        w.to_csv(OUT / f"T2_Sadj_{mode}_all.tsv", sep="\t"); wide[mode] = w
    over = pd.DataFrame({f"S_adj {m}": wide[m]["平均"] for m in MODES})
    over["原始 S within"] = agg[(agg["mode"] == "within") & (agg.truth_set == "all")].groupby("label").S.mean()
    over["原始 S pooled"] = agg[(agg["mode"] == "pooled") & (agg.truth_set == "all")].groupby("label").S.mean()
    # 仅可评真值：全部可评的签名集用"全部真值"的结果，部分可评的用"可评"子集的结果，一个都不可评的签名集不参加
    n_ev = t1.reset_index().groupby("sigset").evaluable.agg(["sum", "size"])
    use = {s: ("all" if r["sum"] == r["size"] else "evaluable") for s, r in n_ev.iterrows() if r["sum"] > 0}
    agg["sigset"] = agg.combo.str.split("|").str[0]
    agg_ev = agg[agg.sigset.map(use) == agg.truth_set]
    agg_ev.to_csv(OUT / "T2_scores_evaluable_long.tsv", sep="\t", index=False)
    wide_ev = {}
    for mode in MODES:
        w = agg_ev[agg_ev["mode"] == mode].pivot(index="label", columns="combo", values="S_adj").reindex(order)
        w["平均"] = w.mean(axis=1); w.to_csv(OUT / f"T2_Sadj_{mode}_evaluable.tsv", sep="\t"); wide_ev[mode] = w
    for mode in MODES:
        over[f"仅可评真值 S_adj {mode}"] = wide_ev[mode]["平均"]
    over["仅可评真值的组合数"] = wide_ev["within"].drop(columns="平均").notna().sum(axis=1)
    over["组合数"] = wide["within"].drop(columns="平均").notna().sum(axis=1)
    over = over.sort_values("S_adj within_noaxis", ascending=False)
    over.to_csv(OUT / "T2_overall.tsv", sep="\t")
    lines += ["## T2 各方法的总体得分（Δk 0–2，全部组合平均）", "",
              "注意：不同方法覆盖的组合数可能不同（见最后一列），平均值只在组合数相同的方法之间可比。", "", md(over), "",
              "### T2a 各组合的 S_adj，基线 = 匹配表达量并去掉通用轴（within_noaxis）", "", md(wide["within_noaxis"]), "",
              "### T2b 各组合的 S_adj，基线 = 匹配表达量（within）", "", md(wide["within"]), "",
              "### T2c 各组合的 S_adj，合并相关（pooled，CanSig 式，对照）", "", md(wide["pooled"]), "",
              "### T2d 仅可评真值：各组合的 S_adj（within_noaxis）", "",
              "签名集的处理：" + "；".join(f"{s} 用{'全部真值' if u == 'all' else '可评子集'}" for s, u in use.items())
              + "；" + "、".join(s for s in n_ev.index if s not in use) + " 没有可评真值，不参加。", "", md(wide_ev["within_noaxis"]), ""]

    fig, axes = plt.subplots(1, 2, figsize=(15, 0.28 * len(order) + 2), sharey=True)
    for ax, mode in zip(axes, ["within_noaxis", "within"]):
        w = wide[mode].drop(columns="平均")
        im = ax.imshow(w.to_numpy(dtype=float), vmin=-0.2, vmax=0.8, cmap="RdBu_r", aspect="auto")
        ax.set_xticks(range(w.shape[1])); ax.set_xticklabels(w.columns, rotation=90, fontsize=6)
        ax.set_yticks(range(len(w))); ax.set_yticklabels(w.index, fontsize=6); ax.set_title(f"S_adj ({mode}), dk 0-2", fontsize=8)
        for i in range(w.shape[0]):
            for j in range(w.shape[1]):
                if np.isfinite(w.iat[i, j]):
                    ax.text(j, i, f"{w.iat[i, j]:.2f}", ha="center", va="center", fontsize=5)
    fig.colorbar(im, ax=axes, shrink=0.6); fig.savefig(OUT / "fig_Sadj_heatmap.png", dpi=180, bbox_inches="tight"); plt.close(fig)

    # ---- T3 各组合的基线和 K 的影响（全部方法平均）
    dk = main_methods(primary(sc)); dk = dk[(dk.truth_set == "all") & (dk.source == "ours")]
    t3 = dk[dk.delta_k.isin([0, 1, 2])].groupby(["combo", "mode"])[["S", "mu0", "S_adj"]].mean().unstack("mode")
    t3.columns = [f"{a} {b}" for a, b in t3.columns]; t3.to_csv(OUT / "T3_baseline_by_combo.tsv", sep="\t")
    t3k = dk.groupby(["mode", "delta_k"])[["S", "mu0", "S_adj"]].mean().unstack("mode")
    t3k.columns = [f"{a} {b}" for a, b in t3k.columns]; t3k.to_csv(OUT / "T3_by_delta_k.tsv", sep="\t")
    lines += ["## T3 各组合的原始得分、基线和校准得分（我们的方法平均，Δk 0–2）", "", md(t3), "",
              "### T3b 随 K 的变化（Δk = K − 真值个数；全部组合、全部方法平均）", "", md(t3k), ""]

    # ---- T4 失败类别（within_noaxis）
    q = main_methods(primary(pt)); q = q[(q["mode"] == "within_noaxis") & q.delta_k.isin([0, 1, 2])]
    t4 = q.groupby(["combo", "category"]).size().unstack(fill_value=0).reindex(columns=CATS, fill_value=0)
    t4 = t4.div(t4.sum(axis=1), axis=0); t4.to_csv(OUT / "T4_categories_by_combo.tsv", sep="\t")
    t4m = q.groupby(["label", "category"]).size().unstack(fill_value=0).reindex(columns=CATS, fill_value=0)
    t4m = t4m.div(t4m.sum(axis=1), axis=0).reindex(order); t4m.to_csv(OUT / "T4_categories_by_method.tsv", sep="\t")
    t4t = (q[q.delta_k == 0].assign(rec=lambda x: x.category == "恢复").groupby(["sigset", "truth", "combo"]).rec.mean()
            .unstack("combo")); t4t.to_csv(OUT / "T4_truth_recovered_fraction.tsv", sep="\t")
    lines += ["## T4 真值的失败类别（within_noaxis，Δk 0–2，占比）", "", "### 按组合", "", md(t4), "", "### 按方法", "", md(t4m), "",
              "### 每个真值在 K = k 时被\"恢复\"的比例（所有方法、种子）", "", md(t4t), ""]

    # ---- T5 程序：未匹配的占比
    r = main_methods(primary(pp)); r = r[r.delta_k.isin([0, 1, 2])]
    t5 = r.assign(u=r.category == "未匹配").pivot_table(index="label", columns="combo", values="u").reindex(order)
    t5["平均"] = t5.mean(axis=1); t5.to_csv(OUT / "T5_unmatched_program_fraction.tsv", sep="\t")
    t5e = r.groupby(["combo", "category"]).agg(n=("eta2_patient", "size"), eta2=("eta2_patient", "mean"),
                                               corr_axis=("corr_with_axis_within", "mean")).unstack("category")
    t5e.columns = [f"{a} {b}" for a, b in t5e.columns]; t5e.to_csv(OUT / "T5_program_properties.tsv", sep="\t")
    lines += ["## T5 未匹配程序的占比（未匹配不算错误：真值只是已知程序的一部分）", "", md(t5), "",
              "### 已匹配 / 未匹配程序的患者解释比例（η²）和与通用轴的相关", "", md(t5e), ""]

    # ---- T6 与 CanSig 得分的方法排序对比
    cs = pd.concat([pd.read_csv(f, sep="\t").assign(sigset=f.name.split("__")[0]) for f in sorted((ROOT / "reports/cansig_scores").glob("*__*.tsv"))],
                   ignore_index=True)
    cs = cs[cs.delta_k.isin([0, 1, 2]) & ((cs.source == "cansig") | cs.extraction.isin(["specificity", "method_native"]))]
    cs["label"] = np.where(cs.source == "cansig", "CanSig:" + cs.method, cs.method)
    cs["combo"] = cs.sigset + "|" + cs.scenario.map(SHORT)
    c = cs.groupby(["label", "combo", "delta_k"]).sc_code.median().groupby(["label", "combo"]).mean().rename("CanSig 得分")
    t6 = pd.concat([c] + [agg[(agg["mode"] == m) & (agg.truth_set == "all")].set_index(["label", "combo"]).S_adj.rename(f"S_adj {m}") for m in MODES],
                   axis=1).dropna()
    t6e = pd.concat([c, agg_ev[agg_ev["mode"] == "within_noaxis"].set_index(["label", "combo"]).S_adj.rename("仅可评真值 S_adj within_noaxis")],
                    axis=1).dropna()
    rank_ev = t6e.groupby("label").mean().corr(method="spearman")
    rank_ev.to_csv(OUT / "T6_rank_correlation_evaluable.tsv", sep="\t")
    by_m = t6.groupby("label").mean()
    rank_all = by_m.corr(method="spearman")
    rank_combo = t6.groupby("combo").apply(lambda x: x.corr(method="spearman")["CanSig 得分"]).drop(columns="CanSig 得分")
    rank_all.to_csv(OUT / "T6_rank_correlation_overall.tsv", sep="\t"); rank_combo.to_csv(OUT / "T6_rank_correlation_by_combo.tsv", sep="\t")
    lines += ["## T6 方法排序与 CanSig 得分的一致性（Spearman 秩相关）", "", "### 全部组合平均后的方法排序", "", md(rank_all), "",
              "### 各组合内", "", md(rank_combo), "", "### 仅可评真值（CanSig 得分也只在这些组合上平均）", "", md(rank_ev), ""]

    # ---- T7 跨种子共识、cNMF density 0.1、种子间波动
    e = primary(sc); e = e[(e["mode"] == "within_noaxis") & (e.truth_set == "all") & e.delta_k.isin([0, 1, 2]) & (e.source == "ours")]
    e["base"] = e.method.str.replace("_seedconsensus", "", regex=False).str.replace("_density0.1", "", regex=False)
    e["variant"] = np.where(e.method.str.contains("seedconsensus"), "跨种子共识", np.where(e.method.str.contains("density0.1"), "density0.1", "单次运行（种子中位数）"))
    t7 = e.groupby(["base", "variant", "combo", "delta_k"]).S_adj.median().groupby(["base", "variant"]).mean().unstack("variant")
    sd = e[e.variant.str.startswith("单次")].groupby(["base", "combo", "delta_k"]).S_adj.agg(["std", "count"])
    t7["种子间标准差（平均）"] = sd[sd["count"] >= 3].groupby("base")["std"].mean()
    t7 = t7.dropna(how="all", subset=[c for c in t7.columns if c != "单次运行（种子中位数）"])
    t7.to_csv(OUT / "T7_consensus_and_seed_sd.tsv", sep="\t")
    lines += ["## T7 单次运行、跨种子共识、种子间波动（S_adj within_noaxis）", "", md(t7, 3), ""]

    # ---- T8 视图
    v = main_methods(sc); v = v[(v.source == "ours") & (v.truth_set == "all") & (v["mode"] == "within_noaxis") & v.delta_k.isin([0, 1, 2])]
    t8 = v.groupby(["method", "view", "combo", "delta_k"]).S_adj.median().groupby(["method", "view"]).mean().unstack("view")
    same = v[v.view == "H"].combo.unique()                      # H 只在发现场景 = 打分场景的组合里有
    vs = v[v.combo.isin(same)]
    t8s = vs.groupby(["method", "view", "combo", "delta_k"]).S_adj.median().groupby(["method", "view"]).mean().unstack("view")
    t8.to_csv(OUT / "T8_views_all_combos.tsv", sep="\t"); t8s.to_csv(OUT / "T8_views_same_dataset_combos.tsv", sep="\t")
    lines += ["## T8 视图的影响（S_adj within_noaxis）", "", "### 全部组合（没有 H）", "", md(t8.reindex([m for m in METHOD_ORDER if m in t8.index])), "",
              f"### 发现场景 = 打分场景的组合（{len(same)} 个，有 H）", "", md(t8s.reindex([m for m in METHOD_ORDER if m in t8s.index])), "",
              "H 视图的基线用的是随机基因集打分，对 H 不一定合适，这一列只作参考。", ""]

    (OUT / "SUMMARY.md").write_text("\n".join(lines))
    print("[完成]", OUT / "SUMMARY.md")


if __name__ == "__main__":
    main()
