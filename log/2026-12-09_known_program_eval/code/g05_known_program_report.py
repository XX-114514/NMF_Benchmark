"""
g05_known_program_report.py —— 汇总 g04 的结果（已知程序的检出概率），三种真值来源并列

来源、做法的归属同 g04：思路和"三种来源并列报告"是用户 2026-12-09 定的；表怎么排、K 怎么分段是 Claude 定的。

输出（reports/<目录>/_summary/）
  truths_all.tsv            全部已知程序：来源、基因数、在高变基因里的个数、筛查读数 sep、是否可评
  detect_by_truth.tsv       每个（场景，已知程序，方法）：运行数、检出概率、两个条件各自的比例、平均 r_best、平均重合基因数、附加对比
  detect_by_truth_K.tsv     同上，再按 K 分段（2–4、5–8、9–12）
  method_by_source.tsv      每个（来源，方法）：对可评的主签名取平均的检出概率、r_best、CanSig 得分（扣随机水平）
  source_agreement.tsv      三种来源之间方法排序的 Spearman 相关
  summary.md                上面几张表的简版

用法：python -I g05_known_program_report.py [目录名，默认 known_program]
"""
import sys
import pathlib

import numpy as np
import pandas as pd

ROOT = pathlib.Path("<NMFBENCH_ROOT>")
NAME = sys.argv[1] if len(sys.argv) > 1 else "known_program"
BASE = ROOT / "reports" / NAME
OUT = BASE / "_summary"
KBAND = lambda k: "K2-4" if k <= 4 else ("K5-8" if k <= 8 else "K9-12")
EXCLUDE = ["NMF_brunet", "NMF_nsNMF"]          # 运行不全时不参加方法间的平均（表里仍然列出）


def load(name):
    fs = [f for f in sorted(BASE.glob(f"*/{name}")) if (f.parent / "score_long.tsv").exists() and (f.parent / "score_long.tsv").stat().st_size > 0]   # 只读已经打完分的场景
    return pd.concat([pd.read_csv(f, sep="\t") for f in fs], ignore_index=True) if fs else pd.DataFrame()


def md(df, floats=2):
    d = df.copy()
    for c in d.columns:
        if d[c].dtype.kind == "f":
            d[c] = d[c].map(lambda v: "" if pd.isna(v) else f"{v:.{floats}f}")
    return "| " + " | ".join(map(str, d.columns)) + " |\n|" + "---|" * d.shape[1] + "\n" + "\n".join("| " + " | ".join(map(str, r)) + " |" for r in d.values)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    T, D, S = load("truths.tsv"), load("detect_long.tsv"), load("score_long.tsv")
    T.to_csv(OUT / "truths_all.tsv", sep="\t", index=False)
    D = D.merge(T[["scenario", "truth", "pathway", "evaluable", "sep"]], on=["scenario", "truth"], how="left")
    D["kband"] = D.K.map(KBAND)
    extra = [c for c in D.columns if c.startswith("extra_")]

    def agg(g):
        r = dict(n_runs=len(g), p_detect=g.detected.mean(), p_hit_cell=g.hit_cell.mean(), p_hit_gene=g.hit_gene.mean(),
                 r_best=g.r_best.mean(), tau=g.tau.mean(), ov=g.ov.mean(), sep_best=g.sep_best.mean())
        if "rH_best" in g:
            r["rH_best"] = g.rH_best.mean()
        for c in extra:
            r[c] = g[c].mean()
        return pd.Series(r)

    keys = ["scenario", "design", "source", "truth", "primary", "evaluable", "method"]
    bt = D.groupby(keys, dropna=False).apply(agg, include_groups=False).reset_index()
    bt.to_csv(OUT / "detect_by_truth.tsv", sep="\t", index=False)
    D.groupby(keys + ["kband"], dropna=False).apply(agg, include_groups=False).reset_index().to_csv(OUT / "detect_by_truth_K.tsv", sep="\t", index=False)

    # 方法之间的比较分两组：单样本场景（不运行 LIGER、GeneNMF）和多样本场景（细胞系当样本）。
    # 每组只比较在该组全部场景都有运行的方法，否则不同方法平均的是不同的真值。
    L = [f"# 已知程序评价汇总（{NAME}，自动生成）", "",
         "做法和数值的归属见 `cansig_pilot/perturb/g04_known_program.py` 开头：思路和三种来源并列由用户 2026-12-09 决定，其余是 Claude 定的。", "",
         "## 1 已知程序与筛查", "",
         md(T[["scenario", "design", "source", "truth", "primary", "n_genes", "n_genes_in_hvg", "n_on", "n_off", "sep", "evaluable", "tau_K5", "tau_K10"]
              + [c for c in T.columns if c.startswith("truth_extra_")]].assign(truth=T.truth.str.split("|").str[1])), "",
         "## 2 每个已知程序的检出概率（全部方法、全部运行合并）", ""]
    pt = D.groupby(["scenario", "design", "source", "truth", "primary", "evaluable"], dropna=False).apply(agg, include_groups=False).reset_index()
    pt["truth"] = pt.truth.str.split("|").str[1]
    L += [md(pt[["scenario", "design", "source", "truth", "evaluable", "n_runs", "p_detect", "p_hit_cell", "p_hit_gene", "r_best", "tau", "ov", "sep_best"] + extra]), ""]

    t2 = pd.read_csv(ROOT / "reports/nmf_scores/summary/T2_overall.tsv", sep="\t", index_col=0) if (ROOT / "reports/nmf_scores/summary/T2_overall.tsv").exists() else None
    g2 = [x for x in sorted((ROOT / "reports/perturb_detect").glob("*/detect_long.tsv")) if x.stat().st_size > 10]
    d2 = pd.concat([pd.read_csv(x, sep="\t") for x in g2], ignore_index=True) if g2 else None
    multi = {sc for sc in D.scenario.unique() if sc.startswith(("mixseq", "jiang", "norman"))}
    sec = 3
    for panel, scs in (("单样本场景", sorted(set(D.scenario) - multi)), ("多样本场景", sorted(multi))):
        if not scs:
            continue
        Dp = D[D.scenario.isin(scs)]
        n_sc = Dp.groupby("method").scenario.nunique()
        methods = sorted(n_sc[n_sc == len(scs)].index)
        dropped = sorted(set(n_sc.index) - set(methods))
        Dp = Dp[Dp.method.isin(methods)]
        tag = "single" if panel == "单样本场景" else "multi"
        btp = bt[bt.scenario.isin(scs) & bt.method.isin(methods)]
        use = btp[btp.primary & btp.evaluable.fillna(False)]
        ms = use.groupby(["source", "method"]).agg(n_truths=("truth", "nunique"), p_detect=("p_detect", "mean"), r_best=("r_best", "mean"), ov=("ov", "mean")).reset_index()
        if len(S):
            s2 = S[S.scenario.isin(scs)].groupby(["source", "method"])[["cansig_code_adj", "cansig_formula_adj"]].mean().reset_index()
            ms = ms.merge(s2, on=["source", "method"], how="left")
        ms.to_csv(OUT / f"method_by_source_{tag}.tsv", sep="\t", index=False)
        keep = [m for m in methods if m not in EXCLUDE]
        wide = ms[ms.method.isin(keep)].pivot(index="method", columns="source", values="p_detect")
        wide_r = ms[ms.method.isin(keep)].pivot(index="method", columns="source", values="r_best")
        ag = pd.concat({"p_detect": wide.corr(method="spearman"), "r_best": wide_r.corr(method="spearman")}).reset_index()
        ag.to_csv(OUT / f"source_agreement_{tag}.tsv", sep="\t", index=False)
        u = Dp[Dp.primary & Dp.evaluable.fillna(False) & Dp.method.isin(keep)]
        mk = u.groupby(["source", "truth", "method", "kband"]).agg(p_detect=("detected", "mean")).reset_index().groupby(["source", "method", "kband"]).p_detect.mean().reset_index()
        mk.to_csv(OUT / f"method_by_source_K_{tag}.tsv", sep="\t", index=False)
        wide_k = mk.groupby(["method", "kband"]).p_detect.mean().unstack("kband")
        comp = pd.DataFrame({"known_p_detect": wide.mean(axis=1), "known_r_best": wide_r.mean(axis=1), "known_p_detect_K2-4": wide_k.get("K2-4")})
        if t2 is not None:
            comp["cansig_data_Sadj_within_noaxis"] = t2["S_adj within_noaxis"].reindex(comp.index)
        if d2 is not None:
            x = d2[(d2["view"] == "Hn") & d2.scenario.isin(scs)]
            comp["g02_r_cv_Hn"] = x.groupby(["scenario", "truth", "method"]).r_cv.mean().groupby("method").mean().reindex(comp.index)
        comp.to_csv(OUT / f"method_compare_other_scores_{tag}.tsv", sep="\t")
        cc = comp.corr(method="spearman")
        cc.to_csv(OUT / f"method_compare_rank_corr_{tag}.tsv", sep="\t")
        n_t = use[use.method == keep[0]].groupby("source").truth.nunique().to_dict() if keep else {}
        L += [f"## {sec} {panel}：{', '.join(scs)}", "",
              f"参加比较的方法 {len(keep)} 个（在全部 {len(scs)} 个场景都有运行；不计 {EXCLUDE}）；未参加：{dropped or '无'}。"
              f"可评的主签名个数：{n_t}。", "",
              f"### {sec}.1 检出概率（可评的主签名等权平均）", "", md(wide.assign(mean=wide.mean(axis=1)).sort_values("mean", ascending=False).reset_index()), "",
              f"### {sec}.2 r_best", "", md(wide_r.assign(mean=wide_r.mean(axis=1)).sort_values("mean", ascending=False).reset_index()), "",
              f"### {sec}.3 检出概率按 K 分段（三种来源平均）", "", md(wide_k.assign(mean=wide_k.mean(axis=1)).sort_values("K2-4", ascending=False).reset_index()), "",
              f"### {sec}.4 三种来源之间方法排序的 Spearman 相关", "", md(ag), "",
              f"### {sec}.5 与其他评分的方法排序比较", "",
              "cansig_data = CanSig 数据（文献签名）上的 S_adj（去通用轴）；g02_r_cv_Hn = 同一组场景上处理标签 / 剂量的留出相关。", "",
              md(comp.sort_values("known_p_detect", ascending=False).reset_index()), "", "Spearman 相关：", "", md(cc.reset_index()), ""]
        sec += 1
    (OUT / "summary.md").write_text("\n".join(L))
    print(f"[完成] {OUT}：{len(T)} 个已知程序，{D[['scenario', 'method', 'K', 'seed']].drop_duplicates().shape[0]} 个运行")


if __name__ == "__main__":
    main()
