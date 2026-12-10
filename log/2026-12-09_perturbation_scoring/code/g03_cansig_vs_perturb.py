"""
g03_cansig_vs_perturb.py —— CanSig 数据上的方法排序，能不能预测一个方法在扰动数据上找不找得到真实扰动

【来源】用户 2026-12-09 的问题（见 g02 开头）。汇总方式、窗口和门槛都是 Claude 定的，未经用户逐项确认。

输入
  reports/perturb_detect/<场景>/{truths,detect_long}.tsv            g02 的输出
  reports/cansig_scores/*.tsv                                       s05：CanSig 自己的评分（sc_code）
  reports/nmf_scores/summary/T2_scores_evaluable_long.tsv           s10：新评分 S_adj（只用可评真值）
输出  reports/perturb_detect/summary/
  A1_truths.tsv                各真值的上限，以及全部方法平均的检测结果
  A2_method_scores.tsv         各方法：CanSig 两种得分 + 扰动上的各项指标
  A3_rank_correlation.tsv      CanSig 得分与扰动检测的秩相关（自助区间、置换 p）
  A4_reliability.tsv           两边各自的排序信度（分半）
  A5_top_vs_bottom.tsv         CanSig 排前 5 与排后 5 的方法，在扰动上的差
  A6_per_truth_correlation.tsv 逐个真值：方法的 CanSig 得分与该真值上 r_cv 的秩相关
  A7_variance.tsv              r_cv 的方差里，方法、真值、K 各占多少
  A8_multisample_methods.tsv   多样本场景（MIX-Seq、Jiang）：加入 LIGER、GeneNMF
  A9_by_study.tsv              各项研究内的方法得分和秩相关
  fig_cansig_vs_perturb.png

口径
  K 窗口：小 K = 3–5，大 K = 8–12（各场景相同）。
  一个方法在一个真值上的读数：每个 K 先对种子取中位数，再在窗口内对 K 取平均。
  方法的扰动得分：先在场景内对真值取平均，再对场景取平均（"按研究"版本：先在研究内对场景取平均，再对研究取平均）。
  "可检测"的真值：不依赖 NMF 的上限 ceiling ≥ DETECTABLE。
  "找到"：r_cv ≥ FOUND_FRAC × ceiling（双向上限；只用上调基因的 ceiling_up 不能用：Jiang 的敲除主要使基因下调，ceiling_up 接近 0）。
"""
import pathlib

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = pathlib.Path("<NMFBENCH_ROOT>")
DET = ROOT / "reports/perturb_detect"
OUT = DET / "summary"
WINDOWS = {"小K(3-5)": [3, 4, 5], "大K(8-12)": [8, 9, 10, 11, 12]}
DETECTABLE, FOUND_FRAC = 0.30, 0.5
N_BOOT, N_SPLIT, N_PERM = 2000, 500, 10000
STUDY = {"sciplex2_a549": "sci-Plex 2", "adamson_upr": "Adamson", "mixseq_pool24": "MIX-Seq"}
FAMILY = {"sklearn_fro": "Frobenius（sklearn）", "sklearn_fro_default": "Frobenius（sklearn）", "RcppML": "Frobenius（RcppML）",
          "sklearn_kl": "KL（sklearn）", "sklearn_kl_default": "KL（sklearn）",
          "sklearn_fro_varnorm": "Frobenius + 基因缩放", "sklearn_fro_varnorm_default": "Frobenius + 基因缩放", "cNMF": "cNMF",
          "fastTopics": "fastTopics", "fastTopics_randinit": "fastTopics", "log1pNMF": "log1pNMF", "log1pNMF_randinit": "log1pNMF",
          "log1pNMF_long": "log1pNMF", "scHPF": "scHPF", "Spectra": "Spectra", "LIGER_iNMF": "LIGER", "GeneNMF": "GeneNMF",
          "GeneNMF_default": "GeneNMF", "NMF_brunet": "NMF brunet", "NMF_nsNMF": "NMF nsNMF"}
SHORT = {"neftel_smartseq2_brain": "NeftelSS2", "neftel_10x_brain": "Neftel10x", "yuan_brain": "Yuan", "couturier_brain": "Couturier",
         "wang_brain": "Wang", "kim_lung": "Kim", "bischoff_lung": "Bischoff", "laughney_lung": "Laughney", "ji_skin": "Ji", "wu_breast": "Wu"}
rng = np.random.default_rng(0)


def study_of(s):
    return STUDY.get(s, "Cook" if s.startswith("cook") else "Jiang" if s.startswith("jiang") else s)


def rho(a, b):
    ok = np.isfinite(a) & np.isfinite(b)
    return spearmanr(a[ok], b[ok])[0] if ok.sum() > 2 else np.nan


def split_half(M):
    """M：方法 × 条目（真值或组合）。随机把条目分两半，两半各自的方法均值之间的秩相关；返回分半相关的平均和 Spearman–Brown 校正值。"""
    M = M.dropna(axis=1, how="any")
    n = M.shape[1]
    rs = []
    for _ in range(N_SPLIT):
        p = rng.permutation(n)
        rs.append(rho(M.iloc[:, p[: n // 2]].mean(axis=1).to_numpy(), M.iloc[:, p[n // 2:]].mean(axis=1).to_numpy()))
    r = float(np.nanmean(rs))
    return r, 2 * r / (1 + r) if r > -1 else np.nan, n


def weighted_mean(M, w):
    """M：方法 × 条目；w：条目的权重（Series，索引与列相同）。"""
    w = w.reindex(M.columns)
    return (M * w).sum(axis=1) / w.sum()


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    # ------------------------------------------------------------------ 读入扰动检测
    tr = pd.concat([pd.read_csv(f, sep="\t") for f in sorted(DET.glob("*/truths.tsv")) if f.stat().st_size > 10], ignore_index=True)
    d = pd.concat([pd.read_csv(f, sep="\t") for f in sorted(DET.glob("*/detect_long.tsv")) if f.stat().st_size > 10], ignore_index=True)
    tr = tr[tr.truth != "off_vs_NT"]                  # Jiang：与逐个靶点的真值重复，不用
    d = d[d.truth != "off_vs_NT"]
    tr["study"] = tr.scenario.map(study_of); d["study"] = d.scenario.map(study_of)
    tr["key"] = tr.scenario + "|" + tr.truth; d["key"] = d.scenario + "|" + d.truth
    tr["detectable"] = tr.ceiling >= DETECTABLE
    tr = tr.set_index("key")
    # 权重：场景等权（场景内真值等权）；研究等权
    n_t = tr.groupby("scenario").size(); n_s = tr.groupby("study").scenario.nunique()
    tr["w_scenario"] = 1 / tr.scenario.map(n_t)
    tr["w_study"] = tr.w_scenario / tr.study.map(n_s)
    # 主视图：有 H 的方法用 Hn；另给签名视图（S-spec；GeneNMF 用 S-native）
    d["viewgroup"] = d.view.map({"Hn": "使用度", "S-spec": "签名", "S-native": "签名"})
    d = d[d.viewgroup.notna()]
    rows = []
    for wname, ks in WINDOWS.items():
        x = d[d.K.isin(ks)]
        g = (x.groupby(["method", "viewgroup", "key", "K"])[["r_cv", "r_lin", "r_full", "ov_best_signed", "ov_up_max"]].median()
              .groupby(["method", "viewgroup", "key"]).agg(["mean", "size"]))
        m = g.xs("mean", axis=1, level=1).copy()
        m["n_K"] = g[("r_cv", "size")]
        m = m[m.n_K == len(ks)].reset_index().assign(window=wname)      # 窗口内的 K 必须齐全
        rows.append(m)
    P = pd.concat(rows, ignore_index=True)
    P["r_full"] = P.r_full.abs()
    P = P.join(tr[["scenario", "study", "family", "ceiling", "ceiling_up", "detectable"]], on="key")
    P["frac_ceiling"] = (P.r_cv / P.ceiling).clip(lower=0)
    P["found"] = (P.r_cv >= FOUND_FRAC * P.ceiling).astype(float)
    P.to_csv(OUT / "A0_method_truth_long.tsv", sep="\t", index=False)

    # ------------------------------------------------------------------ CanSig 一侧
    cs = pd.concat([pd.read_csv(f, sep="\t").assign(sigset=f.name.split("__")[0]) for f in sorted((ROOT / "reports/cansig_scores").glob("*__*.tsv"))],
                   ignore_index=True)
    cs = cs[cs.delta_k.isin([0, 1, 2]) & (cs.source == "ours") & cs.extraction.isin(["specificity", "method_native"])]
    cs = cs[~cs.method.str.contains("seedconsensus|density0.1")]
    cs["combo"] = cs.sigset + "|" + cs.scenario.map(SHORT)
    C1 = cs.groupby(["method", "combo", "delta_k"]).sc_code.median().groupby(["method", "combo"]).mean().unstack("combo")
    ev = pd.read_csv(ROOT / "reports/nmf_scores/summary/T2_scores_evaluable_long.tsv", sep="\t")
    C2 = ev[(ev["mode"] == "within_noaxis") & ~ev.label.str.startswith("CanSig:")].pivot(index="label", columns="combo", values="S_adj")
    CS = {"CanSig原始得分": C1, "新评分S_adj": C2}
    cscore = pd.DataFrame({k: v.mean(axis=1) for k, v in CS.items()})

    # ------------------------------------------------------------------ A1 各真值
    core = [m for m in P.method.unique() if m in cscore.index and m not in ("LIGER_iNMF", "GeneNMF", "GeneNMF_default", "NMF_brunet", "NMF_nsNMF")]
    a1 = tr[["scenario", "study", "truth", "family", "n_cells", "n_samples", "ceiling", "ceiling_up", "detectable"]].copy()
    for wname in WINDOWS:
        x = P[(P.window == wname) & (P.viewgroup == "使用度") & P.method.isin(core)]
        a1[f"r_cv 全部方法平均 {wname}"] = x.groupby("key").r_cv.mean()
        a1[f"r_cv 方法间最小 {wname}"] = x.groupby("key").r_cv.min()
        a1[f"r_cv 方法间最大 {wname}"] = x.groupby("key").r_cv.max()
        a1[f"找到的方法占比 {wname}"] = x.groupby("key").found.mean()
        a1[f"PCA参照 r_cv {wname}"] = P[(P.window == wname) & (P.viewgroup == "使用度") & (P.method == "PCA_ref")].set_index("key").r_cv
    a1.to_csv(OUT / "A1_truths.tsv", sep="\t")

    # ------------------------------------------------------------------ A2–A6：对每个（窗口，视图，真值范围）
    a2, a3, a4, a5, a6, a9 = [], [], [], [], [], []
    scopes = {"全部真值": tr.index, "可检测真值": tr.index[tr.detectable],
              "区分类（contrast+析因）": tr.index[tr.family.isin(["contrast", "factorial"]) & tr.detectable],
              "响应类（response+析因）": tr.index[tr.family.isin(["response", "factorial"]) & tr.detectable]}
    for wname in WINDOWS:
        for vg in ("使用度", "签名"):
            x = P[(P.window == wname) & (P.viewgroup == vg)]
            for metric in ("r_cv", "r_lin", "frac_ceiling", "found", "ov_best_signed"):
                M_all = x.pivot(index="method", columns="key", values=metric)
                for sname, keys in scopes.items():
                    if metric not in ("r_cv",) and sname != "可检测真值":
                        continue
                    M = M_all.reindex(columns=[k for k in keys if k in M_all.columns])
                    Mc = M.loc[[m for m in core if m in M.index]].dropna(axis=1, how="any")      # 15 个方法都有的真值
                    w = tr.w_scenario.reindex(Mc.columns)
                    score = weighted_mean(Mc, w)
                    for m in M.index:                                                   # A2：所有方法（含覆盖不全的）
                        mm = M.loc[[m]].dropna(axis=1)
                        a2.append(dict(window=wname, view=vg, metric=metric, scope=sname, method=m, n_truths=mm.shape[1],
                                       n_scenarios=tr.scenario.reindex(mm.columns).nunique(),
                                       score=float(weighted_mean(mm, tr.w_scenario.reindex(mm.columns)).iloc[0]) if mm.shape[1] else np.nan,
                                       score_by_study=float(weighted_mean(mm, tr.w_study.reindex(mm.columns)).iloc[0]) if mm.shape[1] else np.nan))
                    if metric != "r_cv" and not (metric in ("found", "frac_ceiling", "r_lin", "ov_best_signed") and sname == "可检测真值"):
                        continue
                    for cname, Cm in CS.items():
                        common = [m for m in Mc.index if m in Cm.index]
                        c = Cm.loc[common].mean(axis=1)
                        r_obs = rho(c.to_numpy(), score.loc[common].to_numpy())
                        # 自助：两边同时重抽（扰动：场景内重抽真值；CanSig：重抽组合）
                        boots = []
                        cols_by_s = {s: [k for k in Mc.columns if tr.scenario[k] == s] for s in tr.scenario.reindex(Mc.columns).unique()}
                        for _ in range(N_BOOT):
                            pick = np.concatenate([rng.choice(v, len(v)) for v in cols_by_s.values()])
                            pb = (Mc.loc[common, pick].to_numpy() * w.reindex(pick).to_numpy()).sum(axis=1) / w.reindex(pick).sum()
                            cb = Cm.loc[common].iloc[:, rng.integers(0, Cm.shape[1], Cm.shape[1])].mean(axis=1).to_numpy()
                            boots.append(rho(cb, pb))
                        perm = np.array([rho(rng.permutation(c.to_numpy()), score.loc[common].to_numpy()) for _ in range(N_PERM // 5)])
                        # 按软件合并变体后再算一次
                        fam = pd.DataFrame({"c": c, "p": score.loc[common]}).groupby(pd.Series(FAMILY).reindex(common).to_numpy()).mean()
                        a3.append(dict(window=wname, view=vg, metric=metric, scope=sname, cansig=cname, n_methods=len(common), n_truths=Mc.shape[1],
                                       spearman=r_obs, ci_low=np.nanpercentile(boots, 2.5), ci_high=np.nanpercentile(boots, 97.5),
                                       p_perm=float((np.abs(perm) >= abs(r_obs)).mean()),
                                       n_families=len(fam), spearman_families=rho(fam.c.to_numpy(), fam.p.to_numpy())))
                        if metric == "r_cv":
                            # A5：CanSig 前 5 对后 5
                            order = c.sort_values(ascending=False).index
                            top, bot = list(order[:5]), list(order[-5:])
                            diff = score.loc[top].mean() - score.loc[bot].mean()
                            bd = []
                            for _ in range(N_BOOT):
                                pick = np.concatenate([rng.choice(v, len(v)) for v in cols_by_s.values()])
                                pb = pd.Series((Mc.loc[common, pick].to_numpy() * w.reindex(pick).to_numpy()).sum(axis=1) / w.reindex(pick).sum(), index=common)
                                bd.append(pb.loc[top].mean() - pb.loc[bot].mean())
                            a5.append(dict(window=wname, view=vg, scope=sname, cansig=cname, top5=";".join(top), bottom5=";".join(bot),
                                           perturb_top5=score.loc[top].mean(), perturb_bottom5=score.loc[bot].mean(), diff=diff,
                                           ci_low=np.percentile(bd, 2.5), ci_high=np.percentile(bd, 97.5),
                                           method_spread_max_minus_min=score.max() - score.min()))
                            # A6：逐个真值
                            if sname == "全部真值":
                                for k in Mc.columns:
                                    a6.append(dict(window=wname, view=vg, cansig=cname, key=k, study=tr.study[k], family=tr.family[k],
                                                   ceiling=tr.ceiling[k], detectable=tr.detectable[k],
                                                   spearman=rho(c.to_numpy(), Mc.loc[common, k].to_numpy()),
                                                   r_cv_mean=Mc[k].mean(), r_cv_range=Mc[k].max() - Mc[k].min()))
                            # A9：各研究内
                            if sname == "可检测真值":
                                for st in tr.study.reindex(Mc.columns).unique():
                                    cols = [k for k in Mc.columns if tr.study[k] == st]
                                    sc_st = weighted_mean(Mc[cols], tr.w_scenario.reindex(cols))
                                    a9.append(dict(window=wname, view=vg, cansig=cname, study=st, n_truths=len(cols),
                                                   spearman=rho(c.to_numpy(), sc_st.loc[common].to_numpy()),
                                                   best_method=sc_st.idxmax(), best=sc_st.max(), worst_method=sc_st.idxmin(), worst=sc_st.min()))
                    # A4：信度
                    if metric == "r_cv":
                        r, sb, n = split_half(Mc)
                        a4.append(dict(side="扰动", window=wname, view=vg, scope=sname, n_methods=Mc.shape[0], n_items=n, split_half=r, spearman_brown=sb))
                        st_scores = pd.DataFrame({st: weighted_mean(Mc[[k for k in Mc.columns if tr.study[k] == st]],
                                                                    tr.w_scenario.reindex([k for k in Mc.columns if tr.study[k] == st]))
                                                  for st in tr.study.reindex(Mc.columns).unique()})
                        cc = st_scores.corr(method="spearman").to_numpy()
                        a4.append(dict(side="扰动（研究之间两两）", window=wname, view=vg, scope=sname, n_methods=Mc.shape[0], n_items=st_scores.shape[1],
                                       split_half=float(cc[np.triu_indices_from(cc, 1)].mean()), spearman_brown=np.nan))
    for cname, Cm in CS.items():
        common = [m for m in core if m in Cm.index]
        r, sb, n = split_half(Cm.loc[common])
        a4.append(dict(side=f"CanSig（{cname}），与扰动共有的方法", window="Δk 0–2", view="签名", scope="", n_methods=len(common), n_items=n, split_half=r, spearman_brown=sb))
        allm = [m for m in Cm.index]
        r, sb, n = split_half(Cm.loc[allm])
        a4.append(dict(side=f"CanSig（{cname}），全部无监督方法", window="Δk 0–2", view="签名", scope="", n_methods=len(allm), n_items=n, split_half=r, spearman_brown=sb))

    A2 = pd.DataFrame(a2).join(cscore, on="method")
    A2.to_csv(OUT / "A2_method_scores.tsv", sep="\t", index=False)
    pd.DataFrame(a3).to_csv(OUT / "A3_rank_correlation.tsv", sep="\t", index=False)
    pd.DataFrame(a4).to_csv(OUT / "A4_reliability.tsv", sep="\t", index=False)
    pd.DataFrame(a5).to_csv(OUT / "A5_top_vs_bottom.tsv", sep="\t", index=False)
    pd.DataFrame(a6).to_csv(OUT / "A6_per_truth_correlation.tsv", sep="\t", index=False)
    pd.DataFrame(a9).to_csv(OUT / "A9_by_study.tsv", sep="\t", index=False)

    # ------------------------------------------------------------------ A7 方差分解（使用度视图，15 个方法，全部 K）
    x = d[(d.viewgroup == "使用度") & d.method.isin(core)].groupby(["method", "key", "K"]).r_cv.median().reset_index()
    tot = ((x.r_cv - x.r_cv.mean()) ** 2).sum()
    a7 = []
    for f in ("key", "K", "method"):
        a7.append(dict(factor={"key": "真值（哪个扰动）", "K": "K", "method": "方法"}[f],
                       share=float((x.groupby(f).r_cv.transform("mean") - x.r_cv.mean()).pow(2).sum() / tot)))
    xr = x.copy(); xr["res"] = xr.r_cv - xr.groupby(["key", "K"]).r_cv.transform("mean")
    a7.append(dict(factor="方法（扣掉真值 × K 之后剩余方差里的占比）",
                   share=float(xr.groupby("method").res.transform("mean").pow(2).sum() / xr.res.pow(2).sum())))
    a7.append(dict(factor="真值 × K 一起", share=float(1 - xr.res.pow(2).sum() / tot)))
    pd.DataFrame(a7).to_csv(OUT / "A7_variance.tsv", sep="\t", index=False)

    # ------------------------------------------------------------------ A8 多样本场景：加入 LIGER、GeneNMF（签名视图，大家都有）
    a8 = []
    multi = tr.index[tr.study.isin(["MIX-Seq", "Jiang"]) & tr.detectable]
    for wname in WINDOWS:
        for vg in ("签名", "使用度"):
            x = P[(P.window == wname) & (P.viewgroup == vg) & P.key.isin(multi)]
            for metric in ("r_cv", "found"):
                M = x.pivot(index="method", columns="key", values=metric)
                M = M.loc[M.notna().mean(axis=1) == 1]
                s = weighted_mean(M, tr.w_study.reindex(M.columns))
                for m in s.index:
                    a8.append(dict(window=wname, view=vg, metric=metric, method=m, n_truths=M.shape[1], score=s[m]))
    A8 = pd.DataFrame(a8).join(cscore, on="method")
    A8.to_csv(OUT / "A8_multisample_methods.tsv", sep="\t", index=False)

    # ------------------------------------------------------------------ 图
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.6), sharey=True)
    for ax, (wname, title) in zip(axes, [("小K(3-5)", "K = 3-5"), ("大K(8-12)", "K = 8-12")]):
        s = A2[(A2.window == wname) & (A2["view"] == "使用度") & (A2.metric == "r_cv") & (A2.scope == "可检测真值") & A2.method.isin(core)]
        ax.scatter(s["新评分S_adj"], s.score, s=28, color="#2a6f97")
        for _, r in s.iterrows():
            ax.annotate(r.method, (r["新评分S_adj"], r.score), fontsize=6.5, xytext=(3, 3), textcoords="offset points")
        rr = rho(s["新评分S_adj"].to_numpy(), s.score.to_numpy())
        ax.set_title(f"{title}   Spearman = {rr:.2f} (n = {len(s)})", fontsize=10)
        ax.set_xlabel("Score on CanSig data (S_adj, evaluable truths)")
        ax.grid(alpha=0.3)
    axes[0].set_ylabel("Perturbation data: held-out detection r_cv\n(detectable truths, usage view)")
    fig.tight_layout(); fig.savefig(OUT / "fig_cansig_vs_perturb.png", dpi=180)
    print("[完成]", OUT)


if __name__ == "__main__":
    main()
