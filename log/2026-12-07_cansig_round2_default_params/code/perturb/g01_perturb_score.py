"""
g01_perturb_score.py —— 扰动数据（真值层级 G3）上的评分：程序的使用度是否跟随实验设计

【来源】用户 2026-12-09 决定"先推进扰动数据"。数据预处理和 NMF 运行由另一个会话完成（ext_pilot/，见其 README）；
本脚本只做评分。真值的定义、相关的算法、零分布和所有数值都是 Claude 定的，未经用户逐项确认；这是第一次试算。

和文献签名评分（s09）的关系
----------------------------
相同：匹配、零分布、校准、失败分类都调用 analysis/scoring/nmf_scoring.py 里同一套函数；也同时给两种基线（是否去掉通用轴）。
不同：
 1 真值不是基因签名，而是实验设计本身（剂量、是否敲低、处理时间），定义在使用度层面，不需要"取 50 个基因再打分"。
   所以 H 视图（方法自己的使用度）在这里是主视图；S-spec、S-raw（基因签名再打分）作对照。
 2 每个真值只在一部分细胞上有定义（例如某种药的剂量只对用了这种药的细胞有意义），相关只在这部分细胞上算。
 3 方向不定：敲低一条通路可能让对应程序下降，也可能引起代偿上升。所以用相关的绝对值，方向另记一列。
 4 这 6 个场景都只有一个"样本"，没有患者内 / 患者间之分。

真值（每个场景的每个真值 = 一部分细胞 + 这些细胞上的一个数值）
  sciplex2_a549   4 个：每种药（Dex、SAHA、Nutlin、BMS）的剂量；细胞 = 用了这种药的细胞（含剂量 0 的溶剂对照）
  adamson_upr     3 个：PERK、IRE1、ATF6 是否被敲低（0/1）；细胞 = 全部
  cook_<细胞系>   3 个：TGFB1、EGF、TNF 的处理时间（0 天 < 8 小时 < 1 天 < 3 天 < 7 天）；细胞 = 用这种因子处理、且不在撤药阶段的细胞
                  另记 3 个"撤药"真值（7 天 > 撤药 8 小时 > 1 天 > 3 天），只输出相关，不进入得分。
相关：Spearman（等价于对剂量 / 时间的秩相关；0/1 真值时与 AUC 单调对应），取绝对值。
零分布：2000 个随机基因集（50 个基因，从 4000 个高变基因里等概率抽）的打分，当作"随机程序"；每个 K 抽 1000 次。
        这里没有真值基因，所以不做表达量匹配（与 s09 不同）。
通用轴：2000 个随机基因集打分的平均；去通用轴 = 在每个真值自己的细胞子集里，把双方的秩对通用轴的秩回归后再算相关。

用法：python -I g01_perturb_score.py <场景>
输出：reports/perturb_scores/<场景>/{truths,null,scores_long,per_truth,per_program,withdrawal}.tsv
"""
import sys
import pathlib

import numpy as np
import pandas as pd
import scanpy as sc

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "analysis")); sys.path.insert(0, str(HERE.parent / "analysis" / "scoring"))
import nmf_scoring as ns
import s05_cansig_score as s05

ROOT = s05.ROOT
EXT = ROOT / "ext_pilot"
N_RANDOM, N_DRAWS, SIG_SIZE = 2000, 1000, 50
KS = list(range(2, 13))
CATS = ("恢复", "拆分", "冗余", "被合并", "弱命中", "漏检")
COOK_ON = ["0d", "8h", "1d", "3d", "7d"]
COOK_OFF = ["7d", "8h_rm", "1d_rm", "3d_rm"]


def build_truths(scenario, meta):
    """返回 (主真值, 附加真值)；每个都是 {名字: (细胞掩码, 数值向量)}，数值向量与全部细胞等长，掩码外的值不用。"""
    main, extra = {}, {}
    if scenario.startswith("sciplex2"):
        for d in sorted(meta.cond_drug.unique()):
            main[f"dose_{d}"] = ((meta.cond_drug == d).to_numpy(), meta.cond_dose.to_numpy(dtype=float))
    elif scenario.startswith("adamson"):
        for f in ("PERK", "IRE1", "ATF6"):
            main[f"KD_{f}"] = (np.ones(len(meta), bool), meta[f"cond_{f}"].to_numpy(dtype=float))
    elif scenario.startswith("cook"):
        for t in sorted(meta.cond_treatment.unique()):
            is_t = (meta.cond_treatment == t)
            main[f"time_{t}"] = ((is_t & meta.cond_time.isin(COOK_ON)).to_numpy(),
                                 meta.cond_time.map({v: i for i, v in enumerate(COOK_ON)}).fillna(-1).to_numpy(dtype=float))
            extra[f"withdraw_{t}"] = ((is_t & meta.cond_time.isin(COOK_OFF)).to_numpy(),
                                      meta.cond_time.map({v: i for i, v in enumerate(COOK_OFF)}).fillna(-1).to_numpy(dtype=float))
    else:
        raise ValueError(f"还没有为 {scenario} 定义真值")
    return main, extra


def main():
    scenario = sys.argv[1]
    out = ROOT / "reports/perturb_scores" / scenario
    out.mkdir(parents=True, exist_ok=True)
    inp = EXT / "data/inputs" / scenario
    cells = (inp / "cells.txt").read_text().split()
    hvg = (inp / "genes.txt").read_text().split()
    meta = pd.read_csv(inp / "cell_meta.tsv", sep="\t", index_col=0).loc[cells]
    adata = sc.read_h5ad(EXT / "data/preprocessed" / f"{scenario}.h5ad")[cells].copy()     # X 是 log 归一化后的表达量
    base_cols = list(adata.obs.columns)
    rng = np.random.default_rng(0)

    def activity(sigs, step=200):
        """基因签名（每列一个）→ 细胞 × 签名 的打分（scanpy score_genes，前 50 个基因）。"""
        blocks = []
        for i in range(0, sigs.shape[1], step):
            adata.obs = adata.obs[base_cols]
            names = []
            for c in sigs.columns[i:i + step]:
                sc.tl.score_genes(adata, gene_list=[g for g in sigs[c].dropna().values[:SIG_SIZE] if g in adata.var_names], score_name=str(c))
                names.append(str(c))
            blocks.append(adata.obs[names].to_numpy(dtype=float))
        return np.column_stack(blocks)

    truths, extra = build_truths(scenario, meta)
    t_names = list(truths); m = len(t_names)
    pd.DataFrame([dict(truth=n, kind="main" if n in truths else "extra", n_cells=int(mask.sum()),
                       levels=";".join(f"{v:g}:{int(c)}" for v, c in zip(*np.unique(val[mask], return_counts=True))))
                  for n, (mask, val) in {**truths, **extra}.items()]).to_csv(out / "truths.tsv", sep="\t", index=False)

    # 随机基因集与通用轴
    rand = pd.DataFrame({f"R{i}": rng.choice(hvg, size=SIG_SIZE, replace=False) for i in range(N_RANDOM)})
    Z = activity(rand)
    axis = Z.mean(axis=1)

    def assoc(A, tset):
        """A（细胞 × 列）与各真值的相关（带符号），两种算法。返回 {mode: 真值数 × 列数}。"""
        plain, noax = [], []
        for mask, val in tset.values():
            one = np.zeros(int(mask.sum()), dtype=int)                 # 子集内当作一个"样本"
            plain.append(ns.spearman_pooled(val[mask][:, None], A[mask])[0])
            a = ns.rank_residuals(A[mask], axis[mask], one, min_cells=1)
            v = ns.rank_residuals(val[mask][:, None], axis[mask], one, min_cells=1)
            noax.append(ns.pearson_within(v, a, one, min_cells=1)[0][0])
        return {"plain": np.vstack(plain), "noaxis": np.vstack(noax)}

    R_null = {mode: np.abs(R) for mode, R in assoc(Z, truths).items()}
    null, null_rows = {}, []
    for mode in R_null:
        for K in KS:
            S0, M0 = ns.null_distribution(R_null[mode], K, N_DRAWS, np.random.default_rng(K))
            null[(mode, K)] = (S0, M0)
            null_rows.append(dict(mode=mode, K=K, mu0=S0.mean(), sd0=S0.std(ddof=1),
                                  **{f"tau__{g}": v for g, v in zip(t_names, np.quantile(M0, ns.HIT_QUANTILE, axis=0))}))
    pd.DataFrame(null_rows).to_csv(out / "null.tsv", sep="\t", index=False)
    axis_truth = assoc(axis[:, None], truths)["plain"][:, 0]
    print(f"[真值] {scenario}：{m} 个主真值 {t_names}；通用轴与各真值的相关 {np.round(axis_truth, 2)}", flush=True)

    TT = np.eye(m)                                   # 真值之间按设计互不冗余（不同药的细胞不重叠；敲低因子是平衡设计）
    score_rows, truth_rows, prog_rows, wd_rows = [], [], [], []

    def score_one(meta_run, view, A, names):
        Kp = A.shape[1]
        PP = ns.spearman_pooled(A, A)
        R_all = assoc(A, truths)
        for mode, Rs in R_all.items():
            R = np.abs(Rs)
            S, r_t, assigned = ns.match(R)
            cal = ns.calibrate(S, *null[(mode, min(max(Kp, 2), 12))])
            tcls, pcls, hit, strong = ns.classify(R, cal["tau"], PP, TT)
            score_rows.append(dict(**meta_run, n_programs=Kp, view=view, mode=mode, S=S, mu0=cal["mu0"], S_adj=cal["S_adj"], z=cal["z"],
                                   p_emp=cal["p_emp"], n_truth=m, **{f"n_{c}": tcls.count(c) for c in CATS},
                                   frac_programs_unmatched=pcls.count("未匹配") / Kp))
            for i, g in enumerate(t_names):
                j = assigned[i]
                truth_rows.append(dict(**meta_run, view=view, mode=mode, truth=g, r_t=r_t[i], sign=np.sign(Rs[i, j]) if j >= 0 else 0,
                                       tau=cal["tau"][i], matched_program=names[j] if j >= 0 else "", category=tcls[i],
                                       best_abs_corr=float(R[i].max())))
            if mode == "noaxis":
                for j, nme in enumerate(names):
                    prog_rows.append(dict(**meta_run, view=view, program=nme, category=pcls[j],
                                          hits=";".join(np.array(t_names)[strong[:, j]]), best_truth=t_names[int(R[:, j].argmax())],
                                          best_R=float(R[:, j].max())))
        if extra and view == "H":                    # 撤药：与"处理时间"匹配上的那个程序，在撤药阶段是否回落
            Rw = assoc(A, extra)["plain"]
            Ron = R_all["plain"]
            for i, (g, w) in enumerate(zip(t_names, extra)):
                j = int(np.abs(Ron[i]).argmax())
                wd_rows.append(dict(**meta_run, truth=g, program=names[j], corr_on=Ron[i, j], corr_withdrawal=Rw[i, j]))

    n_runs = 0
    for d in sorted((EXT / "runs" / scenario).glob("*/K*_s*")):
        K, seed = int(d.name.split("_s")[0][1:]), int(d.name.split("_s")[1])
        if K not in KS or not (d / "check.json").exists():
            continue
        meta_run = dict(method=d.parent.name, scenario=scenario, K=K, delta_k=K - m, seed=seed)
        W = pd.read_csv(d / "W.tsv.gz", sep="\t", index_col=0)
        if (d / "H.tsv.gz").exists():
            H = pd.read_csv(d / "H.tsv.gz", sep="\t", index_col=0).T.loc[cells]
            score_one(meta_run, "H", H.to_numpy(dtype=float), list(H.columns))
        for how, view in (("specificity", "S-spec"), ("raw", "S-raw")):
            sigs = s05.nmf_signatures(W, how)
            score_one(meta_run, view, activity(sigs), list(sigs.columns))
        n_runs += 1

    pd.DataFrame(score_rows).to_csv(out / "scores_long.tsv", sep="\t", index=False)
    pd.DataFrame(truth_rows).to_csv(out / "per_truth.tsv", sep="\t", index=False)
    pd.DataFrame(prog_rows).to_csv(out / "per_program.tsv", sep="\t", index=False)
    if wd_rows:
        pd.DataFrame(wd_rows).to_csv(out / "withdrawal.tsv", sep="\t", index=False)
    print(f"[完成] {n_runs} 个运行 → {out}")


if __name__ == "__main__":
    main()
