"""
【已归档】这是 v1.1 的试算脚本（2026-12-08），结果在 reports/scoring_v2_trial/。此后 nmf_scoring.py 的
真值冗余阈值由 0.5 改为 0.4，所以现在重跑本脚本，失败分类会与当时略有不同。正式评分见 ../s09_nmf_score.py。

t01_trial.py —— 新评分的试算：一个"签名集 × 数据集"（发现数据集 = 打分数据集），K = k、k+1、k+2，种子 1

步骤（对应 docs/NMF适配评分计划.md 的各节）：
  1 真值活性和真值筛查（第 3 节）
  2 零分布：2000 个按表达量匹配的随机基因集（第 7.1 节）
  3 每次运行、每种视图：患者内相关 → 全局匹配 → 校准 → 失败分类（第 5–8 节）
视图：S-spec（特异性取前 50 基因）、S-raw（原始载荷取前 50 基因）、H（方法自己的使用度）、
      S-native（GeneNMF 自己输出的签名）。
每种视图都在"全部真值"和"可评真值"上各算一遍；同时算合并（CanSig 式）相关下的同一套量作对照。

用法：python -I t01_trial.py <签名集> <场景>
输出：reports/scoring_v2_trial/<签名集>__<场景>/{truth_screening,null,scores_long,per_truth,per_program}.tsv
"""
import sys, pathlib
import numpy as np, pandas as pd

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE)); sys.path.insert(0, str(HERE.parent))
import nmf_scoring as ns
import s05_cansig_score as s05

ROOT = s05.ROOT
N_RANDOM, N_DRAWS, N_BINS, SIG_SIZE = 2000, 1000, 25, 50      # 随机基因集个数、每个 K 的抽样次数、表达量分档数、签名大小
SEED = 1


def main():
    set_name, scenario = sys.argv[1], sys.argv[2]
    cfg = s05.SIGNATURE_SETS[set_name]
    assert cfg["scoring"] == scenario
    k = cfg["k"]
    Ks = [k, k + 1, k + 2]
    out = ROOT / "reports/scoring_v2_trial" / f"{set_name}__{scenario}"; out.mkdir(parents=True, exist_ok=True)
    corrs = s05.load_module("cansig_corrs", s05.CANSIG / "corrs.py")

    # ---------------- 数据：G1 期细胞，顺序与各方法的输入一致
    inp = ROOT / "data/inputs" / scenario
    cells = (inp / "cells.txt").read_text().split()
    genes = (inp / "genes.txt").read_text().split()
    sample = pd.read_csv(inp / "cell_meta.tsv", sep="\t", index_col=0).loc[cells, "sample"].astype(str).to_numpy()
    adata = corrs.get_adata(ROOT / "data/preprocessed" / f"{scenario}.h5ad")[cells].copy()
    base_cols = list(adata.obs.columns)

    def activity(sigs):
        """基因签名（DataFrame，每列一个签名）→ 细胞 × 签名 的活性矩阵（scanpy score_genes，与 CanSig 相同）。"""
        adata.obs = adata.obs[base_cols]
        names = corrs.score_signature(adata, sigs)
        return adata.obs[names].to_numpy(dtype=float), names

    # ---------------- 1 真值活性和筛查
    gt = pd.read_csv(s05.ZENODO / cfg["annotation"])
    G, gt_names = activity(gt)
    TT, n_pat = ns.spearman_within(G, G, sample)
    TT_pool = ns.spearman_pooled(G, G)
    scr = pd.DataFrame(index=gt_names)
    scr["n_genes_available"] = [len(adata.var_names.intersection(gt[g].dropna().values[:SIG_SIZE])) for g in gt_names]
    scr["eta2_patient"] = [ns.eta2(G[:, i], sample) for i in range(len(gt_names))]
    off = TT - np.eye(len(gt_names)) * 2
    scr["max_within_corr_other_truth"] = off.max(axis=1)
    scr["most_similar_truth"] = [gt_names[j] for j in off.argmax(axis=1)]
    scr["flag_patient_dominated"] = scr.eta2_patient > ns.ETA2_PATIENT
    scr["flag_few_genes"] = scr.n_genes_available < ns.MIN_TRUTH_GENES
    scr["flag_redundant_pair"] = scr.max_within_corr_other_truth >= 0.5
    scr["evaluable"] = ~(scr.flag_patient_dominated | scr.flag_few_genes)
    scr.to_csv(out / "truth_screening.tsv", sep="\t")
    ev = scr.evaluable.to_numpy()
    truth_sets = {"all": np.ones(len(gt_names), bool)}
    if ev.any() and not ev.all():
        truth_sets["evaluable"] = ev
    print(f"[真值] {len(gt_names)} 个，可评 {ev.sum()} 个；参加患者内相关的患者 {n_pat} 个")

    # ---------------- 收集本次试算的运行
    runs = []      # (方法, K, 视图, 活性矩阵 细胞×K', 程序名)
    sig_bins_pool = []
    mean_expr = np.asarray(adata[:, genes].X.mean(axis=0)).ravel()
    gene_bin = pd.Series(pd.qcut(pd.Series(mean_expr).rank(method="first"), N_BINS, labels=False).to_numpy(), index=genes)
    for mdir in sorted(p for p in (ROOT / "runs" / scenario).iterdir() if p.is_dir() and "seedconsensus" not in p.name):
        for K in Ks:
            if mdir.name.startswith("GeneNMF"):
                f = mdir / "seed123" / f"n{K}" / "metasigs.csv"
                if f.exists():
                    sigs = pd.read_csv(f).dropna(axis=1, how="all")
                    A, names = activity(sigs)
                    runs.append((mdir.name, K, "S-native", A, names))
                continue
            d = mdir / f"K{K}_s{SEED}"
            if not (d / "check.json").exists():
                continue
            W = pd.read_csv(d / "W.tsv.gz", sep="\t", index_col=0)
            H = pd.read_csv(d / "H.tsv.gz", sep="\t", index_col=0).T.loc[cells]
            for view, how in (("S-spec", "specificity"), ("S-raw", "raw")):
                sigs = s05.nmf_signatures(W, how)
                A, names = activity(sigs)
                runs.append((mdir.name, K, view, A, names))
                sig_bins_pool += [gene_bin.reindex(sigs[c]).dropna().to_numpy() for c in sigs.columns]
            runs.append((mdir.name, K, "H", H.to_numpy(dtype=float), list(H.columns)))
    print(f"[运行] {len(runs)} 个（方法 × K × 视图）")

    # ---------------- 2 零分布：随机基因集各档的基因数与真实签名的平均分布一致
    rng = np.random.default_rng(0)
    q = np.bincount(np.concatenate(sig_bins_pool).astype(int), minlength=N_BINS).astype(float); q /= q.sum()
    genes_by_bin = [gene_bin.index[gene_bin == b].to_numpy() for b in range(N_BINS)]
    rand = {}
    for i in range(N_RANDOM):
        n_per_bin = rng.multinomial(SIG_SIZE, q)
        rand[f"R{i}"] = np.concatenate([rng.choice(genes_by_bin[b], size=min(n, len(genes_by_bin[b])), replace=False)
                                        for b, n in enumerate(n_per_bin) if n > 0])[:SIG_SIZE]
    rand = pd.DataFrame({c: pd.Series(v) for c, v in rand.items()})
    Z = np.column_stack([activity(rand.iloc[:, i:i + 200])[0] for i in range(0, N_RANDOM, 200)])
    Rn = {"within": ns.spearman_within(G, Z, sample)[0], "pooled": ns.spearman_pooled(G, Z)}
    null, null_rows = {}, []
    for scope in Rn:
        for tname, tmask in truth_sets.items():
            for K in range(2, 13):
                S0, M0 = ns.null_distribution(Rn[scope][tmask], K, N_DRAWS, np.random.default_rng(K))
                null[(scope, tname, K)] = (S0, M0)
                null_rows.append(dict(scope=scope, truth_set=tname, K=K, mu0=S0.mean(), sd0=S0.std(ddof=1),
                                      q95_S=np.quantile(S0, 0.95),
                                      **{f"tau__{g}": v for g, v in zip(np.array(gt_names)[tmask], np.quantile(M0, ns.HIT_QUANTILE, axis=0))}))
    pd.DataFrame(null_rows).to_csv(out / "null.tsv", sep="\t", index=False)
    pd.DataFrame({"bin": range(N_BINS), "fraction_of_signature_genes": q}).to_csv(out / "null_bin_profile.tsv", sep="\t", index=False)

    # ---------------- 3 逐个运行评分
    score_rows, truth_rows, prog_rows = [], [], []
    for method, K, view, A, names in runs:
        Kp = A.shape[1]                                        # 实际的程序数（GeneNMF 可能与 K 不同）
        R = {"within": ns.spearman_within(G, A, sample)[0], "pooled": ns.spearman_pooled(G, A)}
        R_between = ns.spearman_between(G, A, sample)
        PP = {"within": ns.spearman_within(A, A, sample)[0], "pooled": ns.spearman_pooled(A, A)}
        TTs = {"within": TT, "pooled": TT_pool}
        e2 = [ns.eta2(A[:, j], sample) for j in range(Kp)]
        for scope in R:
            for tname, tmask in truth_sets.items():
                Rm = R[scope][tmask]
                S, r_t, assigned = ns.match(Rm)
                cal = ns.calibrate(S, *null[(scope, tname, min(max(Kp, 2), 12))])
                tcls, pcls, hit, strong = ns.classify(Rm, cal["tau"], PP[scope], TTs[scope][np.ix_(tmask, tmask)], assigned)
                score_rows.append(dict(method=method, K=K, delta_k=K - k, n_programs=Kp, view=view, scope=scope, truth_set=tname,
                                       S=S, mu0=cal["mu0"], S_adj=cal["S_adj"], z=cal["z"], p_emp=cal["p_emp"],
                                       n_truth=int(tmask.sum()), **{f"n_{c}": tcls.count(c) for c in ("恢复", "拆分", "冗余", "被合并", "弱命中", "漏检")},
                                       frac_programs_unmatched=pcls.count("未匹配") / Kp))
                if tname == "all":
                    for i, g in enumerate(gt_names):
                        j = assigned[i]
                        truth_rows.append(dict(method=method, K=K, view=view, scope=scope, truth=g, r_t=r_t[i], tau=cal["tau"][i],
                                               matched_program=names[j] if j >= 0 else "", category=tcls[i],
                                               R_within=R["within"][i, j] if j >= 0 else np.nan,
                                               R_pooled=R["pooled"][i, j] if j >= 0 else np.nan,
                                               R_between=R_between[i, j] if j >= 0 else np.nan))
                    if scope == "within":
                        for j, nme in enumerate(names):
                            prog_rows.append(dict(method=method, K=K, view=view, program=nme, category=pcls[j], eta2_patient=e2[j],
                                                  hits=";".join(np.array(gt_names)[strong[:, j]]),
                                                  best_truth=gt_names[int(Rm[:, j].argmax())], best_R=float(Rm[:, j].max())))
    pd.DataFrame(score_rows).to_csv(out / "scores_long.tsv", sep="\t", index=False)
    pd.DataFrame(truth_rows).to_csv(out / "per_truth.tsv", sep="\t", index=False)
    pd.DataFrame(prog_rows).to_csv(out / "per_program.tsv", sep="\t", index=False)
    print("[完成]", out)


if __name__ == "__main__":
    main()
