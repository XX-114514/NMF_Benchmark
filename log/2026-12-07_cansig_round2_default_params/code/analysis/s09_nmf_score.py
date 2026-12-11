"""
s09_nmf_score.py —— 适配 NMF 的评分（v1.3），对一个"签名集 × 发现场景"的全部运行打分

与 s05（CanSig 评分）的关系：打分数据、真值、签名的取法（前 50 基因、scanpy score_genes）完全相同，
读取运行的代码直接复用 s05.iter_signatures；不同的只是"活性向量 → 得分"这一步（公式在 scoring/nmf_scoring.py）。

设定的来源（详见 docs/NMF适配评分计划.md 第 10、12 节）：
  所有阈值最初都是 Claude 的建议值。v1.1 试算（reports/scoring_v2_trial）发现三个问题后，用户在 2026-12-08 决定：
  同时报告两种基线；筛查和冗余按 Claude 推荐的做。具体数值仍是 Claude 选的。

步骤
----
 1 真值活性：打分数据的 G1 细胞上，对真值签名打分。
 2 随机基因集（零分布的材料）：2000 个，每个 50 基因，从打分数据的 4000 个高变基因里抽，
   各表达量档（25 档）的基因数与"真值签名基因"的分布一致。
   （v1.1 试算是按"各方法程序签名"的分布抽；改成按真值，是为了让基线不随参评方法的多少而变。两者的 μ0 相差不到 0.02。）
 3 通用轴 = 2000 个随机基因集打分的平均。
 4 三种相关（mode）：
     within         患者内 Spearman，对患者等权平均                      → 基线"匹配表达量"
     within_noaxis  患者内、把通用轴回归掉之后的偏 Spearman               → 基线"匹配表达量并去掉通用轴"（失败分类以它为准）
     pooled         全部细胞合并的 Spearman（CanSig 的做法，只作对照）
   每种 mode 都用同一种相关去算：真值–程序、真值–随机集（零分布）、真值–真值、程序–程序。
 5 真值筛查：η²、可用基因数只作标注；"可评"的标准是患者内一致性 ——
   把真值基因随机分成两半各打一次分，算两半之间的 within_noaxis 相关（20 次取平均）；
   它要超过"随机基因集同样分两半"的 95% 分位数（v1.2）；并且换算成的信度（Spearman–Brown：2r/(1+r)）不低于 0.5（v1.3 补加，
   因为只用前一条时 26 个真值全部可评）。信度分三档：低 < 0.5 ≤ 中 < 0.7 ≤ 高。一个组合里没有可评真值时，只输出"全部真值"的结果。
 6 每个运行、每种视图、每种 mode、每个真值集合（全部 / 可评）：全局匹配 → 原始得分 S → 用同一 K 的零分布校准 → 失败分类。
   视图：S-spec（特异性取前 50 基因，主视图）、S-raw（原始载荷取前 50）、S-native（方法自己输出的签名：GeneNMF 和 CanSig 的锚点方法）、
         H（方法自己的使用度；只有发现场景 = 打分场景时才有）。
   注意：H 的零分布用的也是随机基因集打分，对 H 不一定合适，H 视图的校准得分只作参考。

用法：python -I s09_nmf_score.py <签名集> <发现场景> [运行目录名，默认 runs]
输出：reports/nmf_scores/<签名集>__<发现场景>/
        truth_screening.tsv  每个真值的标注和是否可评
        null.tsv             每种 mode × 真值集合 × K 的 μ0、sd0 和各真值的命中阈值
        scores_long.tsv      每个运行 × 视图 × mode × 真值集合 一行：S、μ0、S_adj、z、p、各失败类别的个数
        per_truth.tsv        每个运行 × 视图 × mode（全部真值）× 真值 一行：匹配值、阈值、类别
        per_program.tsv      每个运行 × 视图（within_noaxis）× 程序 一行：类别、η²、命中的真值
"""
import sys
import pathlib

import numpy as np
import pandas as pd

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE / "scoring"))
import nmf_scoring as ns
import s05_cansig_score as s05

ROOT = s05.ROOT
N_RANDOM, N_DRAWS, N_BINS, SIG_SIZE = 2000, 1000, 25, 50   # 随机基因集个数、每个 K 的抽样次数、表达量分档数、签名大小
N_COHERENCE_NULL = 200                                     # 用多少个随机基因集估计"一致性"的零分布
KS = list(range(2, 13))
MODES = ("within", "within_noaxis", "pooled")
PRIMARY = "within_noaxis"
CATS = ("恢复", "拆分", "冗余", "被合并", "弱命中", "漏检")
VIEW = {"specificity": "S-spec", "raw": "S-raw", "method_native": "S-native"}


def main():
    set_name, scenario = sys.argv[1], sys.argv[2]
    runs_dir = sys.argv[3] if len(sys.argv) > 3 else "runs"          # 探索性实验：runs_explore → 输出到 reports/nmf_scores_explore
    cfg = s05.SIGNATURE_SETS[set_name]
    k, scoring = cfg["k"], cfg["scoring"]
    out = ROOT / ("reports/nmf_scores" + runs_dir[4:]) / f"{set_name}__{scenario}"
    out.mkdir(parents=True, exist_ok=True)
    corrs = s05.load_module("cansig_corrs", s05.CANSIG / "corrs.py")
    rng = np.random.default_rng(0)

    # ---------------- 数据：打分场景的 G1 细胞
    inp = ROOT / "data/inputs" / scoring
    cells = (inp / "cells.txt").read_text().split()
    hvg = (inp / "genes.txt").read_text().split()
    sample = pd.read_csv(inp / "cell_meta.tsv", sep="\t", index_col=0).loc[cells, "sample"].astype(str).to_numpy()
    adata = corrs.get_adata(ROOT / "data/preprocessed" / f"{scoring}.h5ad")[cells].copy()
    base_cols = list(adata.obs.columns)

    def activity(sigs):
        """基因签名（每列一个）→ 细胞 × 签名 的活性矩阵（scanpy score_genes，与 CanSig 相同）。"""
        adata.obs = adata.obs[base_cols]
        names = corrs.score_signature(adata, sigs)
        return adata.obs[names].to_numpy(dtype=float), list(names)

    def activity_many(sigs, step=200):
        return np.column_stack([activity(sigs.iloc[:, i:i + step])[0] for i in range(0, sigs.shape[1], step)])

    # ---------------- 1 真值活性
    gt = pd.read_csv(s05.ZENODO / cfg["annotation"])
    G, gt_names = activity(gt)
    m = len(gt_names)
    truth_genes = {c: [g for g in gt[c].dropna().values[:SIG_SIZE] if g in adata.var_names] for c in gt.columns}

    # ---------------- 2 随机基因集（按真值基因的表达量分布抽）和 3 通用轴
    mean_expr = np.asarray(adata[:, hvg].X.mean(axis=0)).ravel()
    gene_bin = pd.Series(pd.qcut(pd.Series(mean_expr).rank(method="first"), N_BINS, labels=False).to_numpy(), index=hvg)
    tb = np.concatenate([gene_bin.reindex(v).dropna().to_numpy() for v in truth_genes.values()]).astype(int)
    q = np.bincount(tb, minlength=N_BINS).astype(float); q /= q.sum()
    by_bin = [gene_bin.index[gene_bin == b].to_numpy() for b in range(N_BINS)]

    def random_set():
        n_per_bin = rng.multinomial(SIG_SIZE, q)
        return np.concatenate([rng.choice(by_bin[b], size=min(n, len(by_bin[b])), replace=False)
                               for b, n in enumerate(n_per_bin) if n > 0])[:SIG_SIZE]

    rand = pd.DataFrame({f"R{i}": pd.Series(random_set()) for i in range(N_RANDOM)})
    Z = activity_many(rand)
    axis = Z.mean(axis=1)
    resid = lambda X: ns.rank_residuals(X, axis, sample)
    G_res, Z_res = resid(G), resid(Z)

    def corr(mode, A, B, A_res=None, B_res=None):
        """按 mode 算 A 与 B 各列的相关。within_noaxis 需要残差（没给就现算）。"""
        if mode == "within":
            return ns.spearman_within(A, B, sample)[0]
        if mode == "pooled":
            return ns.spearman_pooled(A, B)
        return ns.pearson_within(resid(A) if A_res is None else A_res, resid(B) if B_res is None else B_res, sample)[0]

    n_pat = ns.spearman_within(G, G, sample)[1]
    TT = {mode: corr(mode, G, G, G_res, G_res) for mode in MODES}
    R_null = {mode: corr(mode, G, Z, G_res, Z_res) for mode in MODES}

    # ---------------- 5 真值筛查
    def halves(genes):
        g = rng.permutation(genes); h = len(g) // 2
        return pd.Series(g[:h]), pd.Series(g[h:2 * h])

    def coherence(gene_lists):
        """每个基因集分两半各打一次分，返回两半之间的 (within_noaxis, within) 相关。"""
        a, b = zip(*[halves(g) for g in gene_lists])
        A = activity_many(pd.DataFrame({f"a{i}": s for i, s in enumerate(a)}))
        B = activity_many(pd.DataFrame({f"b{i}": s for i, s in enumerate(b)}))
        A_res, B_res = resid(A), resid(B)
        w = np.array([ns.spearman_within(A[:, [i]], B[:, [i]], sample)[0][0, 0] for i in range(A.shape[1])])
        n = np.array([ns.pearson_within(A_res[:, [i]], B_res[:, [i]], sample)[0][0, 0] for i in range(A.shape[1])])
        return n, w

    rep = [truth_genes[c] for c in gt.columns for _ in range(ns.COHERENCE_SPLITS)]
    coh_n, coh_w = [x.reshape(m, ns.COHERENCE_SPLITS).mean(axis=1) for x in coherence(rep)]
    null_n, null_w = coherence([rand.iloc[:, i].dropna().to_numpy() for i in range(N_COHERENCE_NULL)])
    coh_thr = float(np.quantile(null_n, ns.COHERENCE_QUANTILE))

    scr = pd.DataFrame(index=gt_names)
    scr["n_genes_available"] = [len(truth_genes[c]) for c in gt.columns]
    scr["eta2_patient"] = [ns.eta2(G[:, i], sample) for i in range(m)]
    scr["corr_with_axis_within"] = ns.spearman_within(G, axis[:, None], sample)[0][:, 0]
    scr["coherence_noaxis"] = coh_n
    scr["coherence_threshold"] = coh_thr
    scr["coherence_within"] = coh_w
    scr["coherence_within_null_q95"] = float(np.quantile(null_w, ns.COHERENCE_QUANTILE))
    off = TT[PRIMARY] - 2 * np.eye(m)
    scr["max_corr_other_truth_noaxis"] = off.max(axis=1)
    scr["most_similar_truth"] = [gt_names[j] for j in off.argmax(axis=1)]
    scr["note_patient_dominated"] = scr.eta2_patient > ns.ETA2_PATIENT          # 只标注
    scr["note_few_genes"] = scr.n_genes_available < ns.MIN_TRUTH_GENES          # 只标注
    scr["flag_redundant_pair"] = scr.max_corr_other_truth_noaxis >= ns.REDUNDANT_TRUTH
    scr["reliability"] = ns.spearman_brown(coh_n)                               # 整个签名打分的患者内信度
    scr["reliability_tier"] = pd.cut(scr.reliability, [-1, ns.MIN_RELIABILITY, 0.7, 2], labels=["低", "中", "高"], right=False).astype(str)
    scr["evaluable"] = (scr.coherence_noaxis > coh_thr) & (scr.reliability >= ns.MIN_RELIABILITY)
    scr.to_csv(out / "truth_screening.tsv", sep="\t")
    ev = scr.evaluable.to_numpy()
    truth_sets = {"all": np.ones(m, bool)}
    if ev.any() and not ev.all():
        truth_sets["evaluable"] = ev
    print(f"[真值] {m} 个，可评 {ev.sum()} 个（一致性阈值 {coh_thr:.3f}）；参加患者内相关的患者 {n_pat} 个；打分数据 {scoring}")

    # ---------------- 4 零分布
    null, null_rows = {}, []
    for mode in MODES:
        for tname, tmask in truth_sets.items():
            for K in KS:
                S0, M0 = ns.null_distribution(R_null[mode][tmask], K, N_DRAWS, np.random.default_rng(K))
                null[(mode, tname, K)] = (S0, M0)
                null_rows.append(dict(mode=mode, truth_set=tname, K=K, mu0=S0.mean(), sd0=S0.std(ddof=1), q95_S=np.quantile(S0, 0.95),
                                      **{f"tau__{g}": v for g, v in zip(np.array(gt_names)[tmask], np.quantile(M0, ns.HIT_QUANTILE, axis=0))}))
    pd.DataFrame(null_rows).to_csv(out / "null.tsv", sep="\t", index=False)
    pd.DataFrame({"bin": range(N_BINS), "fraction_of_truth_genes": q}).to_csv(out / "null_bin_profile.tsv", sep="\t", index=False)

    # ---------------- 6 逐个运行评分
    score_rows, truth_rows, prog_rows = [], [], []

    def score_one(meta, view, A, names):
        Kp = A.shape[1]
        A_res = resid(A)
        e2 = [ns.eta2(A[:, j], sample) for j in range(Kp)]
        ax = ns.spearman_within(A, axis[:, None], sample)[0][:, 0]
        for mode in MODES:
            R = corr(mode, G, A, G_res, A_res)
            PP = corr(mode, A, A, A_res, A_res)
            for tname, tmask in truth_sets.items():
                Rm = R[tmask]
                S, r_t, assigned = ns.match(Rm)
                cal = ns.calibrate(S, *null[(mode, tname, min(max(Kp, 2), 12))])
                tcls, pcls, hit, strong = ns.classify(Rm, cal["tau"], PP, TT[mode][np.ix_(tmask, tmask)])
                score_rows.append(dict(**meta, n_programs=Kp, view=view, mode=mode, truth_set=tname, S=S, mu0=cal["mu0"],
                                       S_adj=cal["S_adj"], z=cal["z"], p_emp=cal["p_emp"], n_truth=int(tmask.sum()),
                                       **{f"n_{c}": tcls.count(c) for c in CATS},
                                       frac_programs_unmatched=pcls.count("未匹配") / Kp))
                if tname != "all":
                    continue
                for i, g in enumerate(gt_names):
                    j = assigned[i]
                    truth_rows.append(dict(**meta, view=view, mode=mode, truth=g, r_t=r_t[i], tau=cal["tau"][i],
                                           matched_program=names[j] if j >= 0 else "", category=tcls[i]))
                if mode == PRIMARY:
                    for j, nme in enumerate(names):
                        prog_rows.append(dict(**meta, view=view, program=nme, category=pcls[j], eta2_patient=e2[j],
                                              corr_with_axis_within=ax[j], hits=";".join(np.array(gt_names)[strong[:, j]]),
                                              best_truth=gt_names[int(Rm[:, j].argmax())], best_R=float(Rm[:, j].max())))

    n_runs = 0
    for source, method, K, seed, how, sigs in s05.iter_signatures(scenario, KS, runs_dir):
        meta = dict(source=source, method=method, scenario=scenario, K=K, delta_k=K - k, seed=seed)
        score_one(meta, VIEW[how], *activity(sigs)); n_runs += 1
    if scenario == scoring:                                    # H 视图：只有在自己的数据上才有
        for d in sorted((ROOT / runs_dir / scenario).glob("*/K*_s*")):
            K, seed = int(d.name.split("_s")[0][1:]), int(d.name.split("_s")[1])
            if K in KS and (d / "check.json").exists() and (d / "H.tsv.gz").exists():
                H = pd.read_csv(d / "H.tsv.gz", sep="\t", index_col=0).T.loc[cells]
                meta = dict(source="ours", method=d.parent.name, scenario=scenario, K=K, delta_k=K - k, seed=seed)
                score_one(meta, "H", H.to_numpy(dtype=float), list(H.columns)); n_runs += 1
    for mdir in sorted((s05.ZENODO / "results" / cfg["cansig_dir"] / "metasigs").glob(f"*/{scenario}_all_0")):   # CanSig 的锚点方法
        for K in KS:
            f = mdir / str(K) / "metasigs.csv"
            if f.exists():
                meta = dict(source="cansig", method=mdir.parent.name, scenario=scenario, K=K, delta_k=K - k, seed=0)
                score_one(meta, "S-native", *activity(pd.read_csv(f).dropna(axis=1, how="all"))); n_runs += 1

    pd.DataFrame(score_rows).to_csv(out / "scores_long.tsv", sep="\t", index=False)
    pd.DataFrame(truth_rows).to_csv(out / "per_truth.tsv", sep="\t", index=False)
    pd.DataFrame(prog_rows).to_csv(out / "per_program.tsv", sep="\t", index=False)
    print(f"[完成] {n_runs} 个（运行 × 视图）→ {out}")


if __name__ == "__main__":
    main()
