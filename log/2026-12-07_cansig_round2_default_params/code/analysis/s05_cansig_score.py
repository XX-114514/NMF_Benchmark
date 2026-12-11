"""
s05_cansig_score.py —— 第二步：按 CanSig 的方法给每次运行打分（单细胞 + bulk）

CanSig 的打分流程（读源码核实，2026-12-04）
-------------------------------------------
单细胞（corrs.py --type scrna）：
 1. 每个签名（真值或方法找到的）取前 50 个基因；
 2. 在"打分场景"的数据上（GBM 签名一律在 Neftel SS2 上打分；Kim 系列在 Kim 上；Ji 在 Ji 上；Wu 在 Wu 上），
    只用 G1 期细胞、全部基因，用 scanpy.tl.score_genes 给每个细胞打分；
 3. 所有签名的细胞打分之间算 Spearman 相关。
bulk（corrs.py --type bulk）：在对应 TCGA 队列上，签名基因的表达先按基因标准化，再取平均作为样本得分，算 Spearman 相关。
得分（eval.get_score，"CanSig-code 口径"）：
 - 负相关截断为 0；每对（签名 s，真值 t）：max(0, ρ(s,t) − max_{t'≠t} max(0, ρ(s,t') − ρ(t,t'))）；
 - 贪心一对一：每次取最大值，删掉对应的行和列；总分除以真值签名数。
另外实现论文公式口径（"CanSig-formula"）：每个真值各取相关最高的签名，允许同一签名被多次选中。

这里第 2–3 步直接调用 CanSig corrs.py 中的函数，得分直接调用 CanSig 的 eval.get_score。
为了省时间，真值签名的细胞打分只算一次；每个运行的签名用同一个 AnnData 覆盖写入，结果与逐次复制相同。

哪些运行会被打分
----------------
- 我们的每个运行（所有 K、所有种子），签名提取两种：specificity（特异性排序前 50）、raw（L1 归一载荷前 50）；
- cNMF 的附件 W_density0.1（记为方法 cNMF_density0.1）；
- s06 生成的跨种子共识（方法名带 _seedconsensus）；
- GeneNMF：直接用它输出的元程序基因（与 CanSig 相同，记为 method_native）；
- 锚点：CanSig 自己保存的各方法签名，用同样的代码重算，并与他们保存的分数对比。

用法：python -I s05_cansig_score.py <签名集> <发现场景>
输出：reports/cansig_scores/<签名集>__<发现场景>.tsv
"""
import sys
import pathlib
import importlib.util

import numpy as np
import pandas as pd

ROOT = pathlib.Path("<NMFBENCH_ROOT>")
CANSIG = ROOT / "code/CanSig-benchmark/scripts/evaluate_signatures"
ZENODO = ROOT / "data/zenodo/extracted/CanSig-benchmark"
EPS = 1e-12
N_GENES = 50

GBM = ["neftel_smartseq2_brain", "neftel_10x_brain", "yuan_brain", "couturier_brain", "wang_brain"]
LUAD = ["kim_lung", "bischoff_lung", "laughney_lung"]
SIGNATURE_SETS = {   # 抄自 CanSig 配置（Zenodo configs/config_*.yml）
    "neftel_4": dict(annotation="annotations/Neftel_4.csv", k=4, scoring="neftel_smartseq2_brain", scenarios=GBM, cansig_dir="gbm"),
    "neftel_6": dict(annotation="annotations/Neftel_6.csv", k=6, scoring="neftel_smartseq2_brain", scenarios=GBM, cansig_dir="gbm"),
    "kim_3":    dict(annotation="annotations/kim_3.csv", k=3, scoring="kim_lung", scenarios=LUAD, cansig_dir="luad"),
    "ji_3":     dict(annotation="annotations/ji_skin.csv", k=3, scoring="ji_skin", scenarios=["ji_skin"], cansig_dir="scc"),
    "wu_4":     dict(annotation="annotations/wu_4.csv", k=4, scoring="wu_breast", scenarios=["wu_breast"], cansig_dir="breast"),
    "wu_6":     dict(annotation="annotations/wu_6.csv", k=6, scoring="wu_breast", scenarios=["wu_breast"], cansig_dir="breast"),
}
BULK = {"gbm": "TCGA_data/GBM/GBM_gex_fpkm_uq.csv", "luad": "TCGA_data/LUAD/LUAD_gex_fpkm_uq.csv",
        "breast": "TCGA_data/BRCA/BRCA_gex_fpkm_uq.csv"}   # CanSig 配置中的 bulk_path（Ji 没有 bulk）


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def nmf_signatures(W, how):
    """W（基因 × K）→ 每个程序前 50 个基因（列 'Sig. 1'...，与 CanSig 格式相同）。"""
    Wn = W / W.sum(axis=0)
    rank_by = np.log2((Wn + EPS).div(Wn.mean(axis=1) + EPS, axis=0)) if how == "specificity" else Wn
    return pd.DataFrame({f"Sig. {i + 1}": list(rank_by[p].sort_values(ascending=False).index[:N_GENES])
                         for i, p in enumerate(W.columns)})


def formula_score(corr, gts, sigs):
    """论文公式口径（见文件开头）。"""
    c = corr.clip(lower=0)
    total = 0.0
    for i in gts:
        best = c.loc[sigs, i].astype(float).idxmax()
        penalty = max([0.0] + [max(0.0, c.loc[best, j] - c.loc[i, j]) for j in gts if j != i])
        total += max(0.0, c.loc[best, i] - penalty)
    return total / len(gts)


def iter_signatures(scenario, Ks, runs_dir="runs"):
    """逐个产生 (来源, 方法, K, 种子, 提取方式, 签名 DataFrame)。runs_dir：运行所在的目录名（探索性实验用 runs_explore）。"""
    root = ROOT / runs_dir / scenario
    for d in sorted(root.glob("*/K*_s*")):
        K, seed = int(d.name.split("_s")[0][1:]), int(d.name.split("_s")[1])
        if K not in Ks or not (d / "check.json").exists():
            continue
        W = pd.read_csv(d / "W.tsv.gz", sep="\t", index_col=0)
        for how in ("specificity", "raw"):
            yield "ours", d.parent.name, K, seed, how, nmf_signatures(W, how)
        if (d / "W_density0.1.tsv.gz").exists():
            W2 = pd.read_csv(d / "W_density0.1.tsv.gz", sep="\t", index_col=0)
            for how in ("specificity", "raw"):
                yield "ours", d.parent.name + "_density0.1", K, seed, how, nmf_signatures(W2, how)
    for f in sorted(list(root.glob("GeneNMF*/seed*/n*/metasigs.csv")) + list(root.glob("*_mp/seed*/n*/metasigs.csv"))):   # GeneNMF；探索实验的元程序
        K, seed = int(f.parent.name[1:]), int(f.parent.parent.name[4:])
        if K in Ks:
            yield "ours", f.parent.parent.parent.name, K, seed, "method_native", pd.read_csv(f).dropna(axis=1, how="all")


def main():
    set_name, scenario = sys.argv[1], sys.argv[2]
    cfg = SIGNATURE_SETS[set_name]
    corrs = load_module("cansig_corrs", CANSIG / "corrs.py")
    evalm = load_module("cansig_eval", CANSIG / "eval.py")
    out = ROOT / "reports/cansig_scores"
    out.mkdir(parents=True, exist_ok=True)
    gt = pd.read_csv(ZENODO / cfg["annotation"])
    Ks = list(range(2, 13))

    # 单细胞打分数据（G1 细胞），真值签名只打分一次
    adata = corrs.get_adata(ROOT / "data/preprocessed" / f"{cfg['scoring']}.h5ad")
    gt_names = corrs.score_signature(adata, gt)
    base_cols = list(adata.obs.columns)
    print(f"[单细胞] 打分数据 {cfg['scoring']}：{adata.n_obs} 个 G1 细胞；真值 {gt_names}")
    bulk = None
    if cfg["cansig_dir"] in BULK:
        bulk = pd.read_csv(ZENODO / BULK[cfg["cansig_dir"]], index_col=0)
        print(f"[bulk] {BULK[cfg['cansig_dir']]}：{bulk.shape[0]} 个样本 × {bulk.shape[1]} 个基因")

    def score(sigs):
        adata.obs = adata.obs[base_cols]                       # 清掉上一个运行的签名列
        sig_names = corrs.score_signature(adata, sigs)
        corr = corrs.corr_signatures(adata.obs, gt_names, sig_names).drop(columns="signature_type")
        res = dict(sc_code=evalm.get_score(corr, list(gt_names), list(sig_names)),
                   sc_formula=formula_score(corr, gt_names, sig_names), n_sigs=len(sig_names))
        if bulk is not None:
            g, s, sc = corrs.score_dataset(bulk_data=bulk, metasignature=sigs, truesignature=gt)
            bc = corrs.corr_signatures(sc, g, s).drop(columns="signature_type")
            res["bulk_code"] = evalm.get_score(bc, list(g), list(s))
        return res

    rows = []
    for source, method, K, seed, how, sigs in iter_signatures(scenario, Ks):
        rows.append(dict(source=source, method=method, scenario=scenario, K=K, delta_k=K - cfg["k"], seed=seed,
                         extraction=how, **score(sigs)))
    print(f"[我们的运行] {len(rows)} 条")

    # 锚点：CanSig 保存的各方法签名
    mroot = ZENODO / "results" / cfg["cansig_dir"] / "metasigs"
    for typ in ("scrna", "bulk"):
        pass
    for mdir in sorted(mroot.glob(f"*/{scenario}_all_0")):
        method = mdir.parent.name
        stored = {}
        for typ in ("scrna", "bulk"):
            p = ZENODO / "results" / cfg["cansig_dir"] / f"scores/method/{typ}/{method}/{scenario}_all_0/{set_name}.csv"
            stored[typ] = pd.read_csv(p, index_col=0) if p.exists() else None
        for K in Ks:
            f = mdir / str(K) / "metasigs.csv"
            if not f.exists():
                continue
            r = score(pd.read_csv(f).dropna(axis=1, how="all"))
            for typ, key in (("scrna", "sc_stored"), ("bulk", "bulk_stored")):
                s = stored[typ]
                r[key] = float(s.loc["scores", str(K)]) if s is not None and str(K) in s.columns else np.nan
            rows.append(dict(source="cansig", method=method, scenario=scenario, K=K, delta_k=K - cfg["k"], seed=0,
                             extraction="method_native", **r))
    df = pd.DataFrame(rows)
    df.to_csv(out / f"{set_name}__{scenario}.tsv", sep="\t", index=False)
    a = df[df.source == "cansig"]
    if len(a):
        d = (a["sc_code"] - a["sc_stored"]).abs()
        print(f"[锚点] CanSig 方法 {len(a)} 条：单细胞得分与其保存值的中位差 {d.median():.4f}，最大差 {d.max():.4f}")
    print(f"[保存] {out / f'{set_name}__{scenario}.tsv'}：共 {len(df)} 条")


if __name__ == "__main__":
    main()
