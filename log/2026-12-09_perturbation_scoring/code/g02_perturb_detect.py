"""
g02_perturb_detect.py —— 扰动数据上的直接检测：一个方法找到的程序，能不能把"受了什么扰动"分出来

【来源】用户 2026-12-09 的问题："CanSig 的排序在扰动数据上是否有实际意义；CanSig 排序高的算法实际上能发现真实的扰动吗"。
本脚本的做法、真值定义和所有数值都是 Claude 定的，未经用户逐项确认。它不替换 g01，是一个独立的、更直接的检验。

和 g01 的区别
--------------
g01 给的是一个校准后的综合得分 S_adj（匹配 + 随机基因集零分布 + 失败分类）。这里只问一件事，并且不依赖零分布：
 1 留出检测 r_cv：把细胞随机分成两半；在一半上选出与真值相关最强的那个程序（连同方向），在另一半上读它与真值的相关。
   因为"选"和"读"用的是不同的细胞，K 越大可选的程序越多这件事不会抬高读数，所以不需要随机基线来校准。
 2 全部程序的线性读出 r_lin：在一半上用全部 K 个程序线性拟合真值，在另一半上读相关。信息被拆到几个程序里时它仍能读出来。
 3 不依赖 NMF 的上限 ceiling：在一半细胞上直接用真值挑出上调 / 下调各 50 个基因，在另一半上打分。
   它回答"这个扰动在转录组里到底有没有可检测的信号"；上限很低的真值，找不到不能算方法的失败。
 4 基因层面：程序的前 50 个基因（按特异性）与实验本身的差异基因（上调 / 下调各 50 个）重合多少。
 5 参照：对数归一化后的 PCA 前 K 个主成分，当作一个"方法"走同样的流程。

真值分两类
----------
 response（响应）：剂量 / 处理时间 / 是否敲低，定义同 g01；
 contrast（区分）：在时间或剂量相当的受处理细胞里，"是这种处理"对"是别的处理"。它要求程序能分清是哪一种扰动，
                  随培养时间一起变的通用程序、对所有药都响应的应激程序在这里得不到分。
 Adamson 是 2×2×2 析因设计，一个因子的敲低本来就是对着其他因子的各种组合比的，两类都算它。

多样本场景（MIX-Seq：24 个细胞系；Jiang：6 个细胞系）一律用"样本内"相关：先在每个细胞系内部把数值换成秩并标准化，再合并计算。
Jiang 的真值：先对每个靶基因做"敲除 对 非靶向对照（NT）"的上限筛查，上限 ≥ EFFECT_MIN 的算"有效靶点"；
 response = 每个有效靶点 对 NT；contrast = 全部细胞里"有效靶点" 对 "其余"（其余 = NT + 无效靶点，通路照常开着）。

视图
----
 Hn      方法自己的使用度，每个细胞除以该细胞各程序使用度之和（主视图；去掉文库大小的影响）
 H       方法自己的使用度，原始值
 S-spec  每个程序按特异性取前 50 个基因，用 scanpy score_genes 打分（与 CanSig 数据上的主视图相同）
 S-native GeneNMF 自己输出的元程序基因（GeneNMF 没有 W、H）

用法：python -I g02_perturb_detect.py <场景>
输出：reports/perturb_detect/<场景>/{truths.tsv, detect_long.tsv, jiang_screen.tsv}
"""
import os
import sys
import pathlib

import numpy as np
import pandas as pd
import scanpy as sc
from scipy.stats import rankdata

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "analysis"))
import s05_cansig_score as s05

ROOT = s05.ROOT
EXT = ROOT / "ext_pilot"
KS = list(range(2, 13))
SIG_SIZE = 50
N_REPEATS = 3            # 对半切分重复几次（每次两个方向）
MIN_CELLS_SAMPLE = 10    # 一个样本在某个真值的细胞子集里至少这么多细胞，且真值不是常数，才参加
EFFECT_MIN = 0.30        # Jiang：靶点的上限（敲除 对 NT）不低于它才算"有效靶点"
RIDGE = 1e-3
MAX_RUNS = int(os.environ.get("G02_MAX_RUNS", "0"))   # 只用于试跑：最多处理多少个运行（0 = 全部）
OUT_NAME = os.environ.get("G02_OUT", "perturb_detect")
COOK_ON = ["0d", "8h", "1d", "3d", "7d"]
COOK_LATE = ["1d", "3d", "7d"]


# ---------------------------------------------------------------- 基础函数
def ranks_within(M, codes):
    """M（n 或 n×p）在每个样本内部换成秩（并列取平均秩）。"""
    M = np.asarray(M, dtype=float)
    M = M[:, None] if M.ndim == 1 else M
    R = np.empty_like(M)
    for c in np.unique(codes):
        i = codes == c
        R[i] = rankdata(M[i], axis=0)
    return R


def z_within(M, codes):
    """每个样本内部减均值、除标准差；样本内方差为 0 的列记 0。"""
    M = np.asarray(M, dtype=float)
    M = M[:, None] if M.ndim == 1 else M
    Z = np.zeros_like(M)
    for c in np.unique(codes):
        i = codes == c
        C = M[i] - M[i].mean(axis=0)
        sd = C.std(axis=0)
        Z[i] = np.divide(C, sd, out=np.zeros_like(C), where=sd > 0)
    return Z


def corr_within(Rt, RA, codes):
    """样本内相关：真值的秩 Rt（n×1）与各列 RA（n×p）。只在真值在样本内有变化的细胞上平均。返回长度 p。"""
    zt, zA = z_within(Rt, codes), z_within(RA, codes)
    ok = zt[:, 0] != 0
    return (zt[ok] * zA[ok]).mean(axis=0) if ok.any() else np.zeros(RA.shape[1])


class Truth:
    """一个真值 = 一部分细胞 idx + 这些细胞上的数值 val + 样本编号 codes；预先切好对半分组。"""

    def __init__(self, name, family, mask, values, sample, rng):
        idx = np.flatnonzero(mask)
        val, smp = np.asarray(values, dtype=float)[idx], np.asarray(sample)[idx]
        keep = np.zeros(len(idx), dtype=bool)
        for s in pd.unique(smp):                      # 去掉细胞太少或真值是常数的样本
            i = smp == s
            if i.sum() >= MIN_CELLS_SAMPLE and np.unique(val[i]).size > 1:
                keep |= i
        self.name, self.family = name, family
        self.idx, self.val = idx[keep], val[keep]
        self.codes = pd.factorize(smp[keep])[0]
        self.n_samples = int(self.codes.max() + 1) if keep.any() else 0
        self.Rt = ranks_within(self.val, self.codes) if keep.any() else None
        self.folds = []                               # 每次重复：一个 0/1 数组，按（样本，真值水平）分层
        for _ in range(N_REPEATS):
            f = np.zeros(len(self.idx), dtype=int)
            strata = pd.factorize(pd.Series(self.codes).astype(str) + "|" + pd.Series(self.val).astype(str))[0]
            for s in np.unique(strata):
                i = np.flatnonzero(strata == s)
                f[rng.permutation(i)[::2]] = 1
            self.folds.append(f)

    def detect(self, A):
        """A：全部细胞 × p 的程序活性。返回 dict：r_full（带符号、绝对值最大者）、最佳程序、r_cv、r_lin。"""
        RA = ranks_within(A[self.idx], self.codes)
        full = corr_within(self.Rt, RA, self.codes)
        j = int(np.abs(full).argmax())
        cv, lin, same = [], [], []
        for f in self.folds:
            for a in (0, 1):
                tr, te = f == a, f != a
                r_tr = corr_within(self.Rt[tr], RA[tr], self.codes[tr])
                jt = int(np.abs(r_tr).argmax())
                r_te = corr_within(self.Rt[te], RA[te], self.codes[te])
                cv.append(np.sign(r_tr[jt]) * r_te[jt])
                same.append(jt == j)
                ztr, zAtr = z_within(self.Rt[tr], self.codes[tr])[:, 0], z_within(RA[tr], self.codes[tr])
                beta = np.linalg.solve(zAtr.T @ zAtr + RIDGE * len(ztr) * np.eye(RA.shape[1]), zAtr.T @ ztr)
                pred = z_within(RA[te], self.codes[te]) @ beta
                zte = z_within(self.Rt[te], self.codes[te])[:, 0]
                ok = zte != 0
                lin.append(np.corrcoef(pred[ok], zte[ok])[0, 1] if pred[ok].std() > 0 else 0.0)
        return dict(r_full=float(full[j]), best=j, r_cv=float(np.mean(cv)), r_lin=float(np.mean(lin)),
                    pick_stable=float(np.mean(same)), r_all=full)

    def supervised(self, X, genes):
        """不依赖 NMF 的上限，以及全部细胞上的差异基因。X：全部细胞 × 基因（对数归一化，HVG）。"""
        Xs = X[self.idx]

        def gene_corr(i):
            zt = z_within(self.Rt[i], self.codes[i])[:, 0]
            C = np.zeros_like(Xs[i], dtype=np.float64)
            for c in np.unique(self.codes[i]):
                k = self.codes[i] == c
                C[k] = Xs[i][k] - Xs[i][k].mean(axis=0)
            sd = C.std(axis=0)
            return np.divide(C.T @ zt / len(zt), sd, out=np.zeros(C.shape[1]), where=sd > 0)

        both, up_only = [], []
        for f in self.folds:
            for a in (0, 1):
                tr, te = f == a, f != a
                order = np.argsort(gene_corr(tr))
                dn, up = order[:SIG_SIZE], order[-SIG_SIZE:]
                s_up = Xs[te][:, up].mean(axis=1)
                s_both = s_up - Xs[te][:, dn].mean(axis=1)
                r = corr_within(self.Rt[te], ranks_within(np.column_stack([s_both, s_up]), self.codes[te]), self.codes[te])
                both.append(r[0]); up_only.append(r[1])
        order = np.argsort(gene_corr(np.ones(len(self.idx), dtype=bool)))
        self.de_dn, self.de_up = set(genes[order[:SIG_SIZE]]), set(genes[order[-SIG_SIZE:]])
        self.ceiling, self.ceiling_up = float(np.mean(both)), float(np.mean(up_only))
        return self.ceiling


# ---------------------------------------------------------------- 各场景的真值
def build_truths(scenario, meta, X, genes, rng, out):
    smp = meta["sample"].to_numpy()
    one = np.zeros(len(meta), dtype=int)
    T = []
    if scenario.startswith("sciplex2"):
        drugs = sorted(meta.cond_drug.unique())
        dose = meta.cond_dose.to_numpy(dtype=float)
        for d in drugs:
            T.append(Truth(f"dose_{d}", "response", (meta.cond_drug == d).to_numpy(), dose, one, rng))
        high = dose >= 10                                                       # 最高的三个剂量
        for d in drugs:
            T.append(Truth(f"is_{d}", "contrast", high, (meta.cond_drug == d).to_numpy(), one, rng))
    elif scenario.startswith("adamson"):
        for f in ("PERK", "IRE1", "ATF6"):
            T.append(Truth(f"KD_{f}", "factorial", np.ones(len(meta), bool), meta[f"cond_{f}"].to_numpy(dtype=float), one, rng))
    elif scenario.startswith("cook"):
        time = meta.cond_time.map({v: i for i, v in enumerate(COOK_ON)}).fillna(-1).to_numpy(dtype=float)
        treats = sorted(meta.cond_treatment.unique())
        for t in treats:
            T.append(Truth(f"time_{t}", "response", ((meta.cond_treatment == t) & meta.cond_time.isin(COOK_ON)).to_numpy(), time, one, rng))
        late = meta.cond_time.isin(COOK_LATE).to_numpy()
        for t in treats:                                                        # 同一时间点内部比较：样本 = 时间点
            T.append(Truth(f"is_{t}", "contrast", late, (meta.cond_treatment == t).to_numpy(), meta.cond_time.to_numpy(), rng))
    elif scenario.startswith("mixseq"):
        drugs = [d for d in sorted(meta.cond_drug.unique()) if d != "control"]
        for h in sorted(meta.cond_time_h.unique()):
            at = (meta.cond_time_h == h).to_numpy()
            for d in drugs:
                T.append(Truth(f"{d}_{h}h_vs_ctrl", "response", at & meta.cond_drug.isin([d, "control"]).to_numpy(),
                               (meta.cond_drug == d).to_numpy(), smp, rng))
            for d in drugs:
                T.append(Truth(f"is_{d}_{h}h", "contrast", at & (meta.cond_drug != "control").to_numpy(),
                               (meta.cond_drug == d).to_numpy(), smp, rng))
    elif scenario.startswith("jiang"):
        tg = meta.cond_target_gene.to_numpy()
        rows, eff = [], []
        for g in sorted(set(tg) - {"NT"}):
            t = Truth(f"KO_{g}", "response", np.isin(tg, [g, "NT"]), tg == g, smp, rng)
            if t.n_samples == 0:
                continue
            c = t.supervised(X, genes)
            rows.append(dict(target=g, n_cells=len(t.idx), ceiling=c, ceiling_up=t.ceiling_up, effective=c >= EFFECT_MIN))
            if c >= EFFECT_MIN:
                eff.append(g); T.append(t)
        pd.DataFrame(rows).sort_values("ceiling", ascending=False).to_csv(out / "jiang_screen.tsv", sep="\t", index=False)
        print(f"[Jiang 筛查] {len(rows)} 个靶点，有效（上限 ≥ {EFFECT_MIN}）{len(eff)} 个：{eff}", flush=True)
        if eff:
            T.append(Truth("off_vs_NT", "response", np.isin(tg, eff + ["NT"]), np.isin(tg, eff), smp, rng))
            T.append(Truth("off_vs_rest", "contrast", np.ones(len(meta), bool), np.isin(tg, eff), smp, rng))
    else:
        raise ValueError(f"还没有为 {scenario} 定义真值")
    T = [t for t in T if t.n_samples > 0]
    for t in T:
        if not hasattr(t, "ceiling"):
            t.supervised(X, genes)
    return T


def main():
    scenario = sys.argv[1]
    out = ROOT / "reports" / OUT_NAME / scenario
    out.mkdir(parents=True, exist_ok=True)
    inp = EXT / "data/inputs" / scenario
    cells = (inp / "cells.txt").read_text().split()
    hvg = np.array((inp / "genes.txt").read_text().split())
    meta = pd.read_csv(inp / "cell_meta.tsv", sep="\t", index_col=0).loc[cells]
    adata = sc.read_h5ad(EXT / "data/preprocessed" / f"{scenario}.h5ad")[cells].copy()      # X：对数归一化
    base_cols = list(adata.obs.columns)
    Xh = adata[:, hvg].X
    Xh = np.asarray(Xh.todense() if hasattr(Xh, "todense") else Xh, dtype=np.float32)
    rng = np.random.default_rng(0)

    truths = build_truths(scenario, meta, Xh, hvg, rng, out)
    pd.DataFrame([dict(scenario=scenario, truth=t.name, family=t.family, n_cells=len(t.idx), n_samples=t.n_samples,
                       levels=";".join(f"{v:g}:{int(c)}" for v, c in zip(*np.unique(t.val, return_counts=True))),
                       ceiling=t.ceiling, ceiling_up=t.ceiling_up) for t in truths]).to_csv(out / "truths.tsv", sep="\t", index=False)
    print(f"[真值] {scenario}：" + "，".join(f"{t.name}({t.ceiling:.2f})" for t in truths), flush=True)

    def activity(sigs):
        """基因签名（每列一个）→ 细胞 × 签名 的打分（scanpy score_genes，前 50 个基因）。"""
        adata.obs = adata.obs[base_cols]
        names = []
        for c in sigs.columns:
            sc.tl.score_genes(adata, gene_list=[g for g in sigs[c].dropna().values[:SIG_SIZE] if g in adata.var_names], score_name=str(c))
            names.append(str(c))
        return adata.obs[names].to_numpy(dtype=float)

    rows = []

    def record(meta_run, view, A, sigs=None):
        for t in truths:
            d = t.detect(A)
            row = dict(**meta_run, view=view, truth=t.name, family=t.family, n_programs=A.shape[1],
                       r_full=d["r_full"], r_cv=d["r_cv"], r_lin=d["r_lin"], pick_stable=d["pick_stable"], best_program=d["best"] + 1)
            if sigs is not None:                      # 基因层面：程序前 50 个基因与差异基因的重合
                sets = [set(sigs[c].dropna().values[:SIG_SIZE]) for c in sigs.columns]
                row["ov_up_max"] = max(len(s & t.de_up) for s in sets)
                row["ov_dn_max"] = max(len(s & t.de_dn) for s in sets)
                row["ov_best_signed"] = len(sets[d["best"]] & (t.de_up if d["r_full"] > 0 else t.de_dn))   # 程序顺序与 W 的列相同
            rows.append(row)

    # 参照：PCA
    Z = (Xh - Xh.mean(axis=0)) / np.where(Xh.std(axis=0) > 0, Xh.std(axis=0), 1)
    U, S, _ = np.linalg.svd(np.clip(Z, -10, 10), full_matrices=False)
    PCs = U[:, :max(KS)] * S[:max(KS)]
    for K in KS:
        for view in ("Hn", "H"):
            record(dict(method="PCA_ref", scenario=scenario, K=K, seed=0), view, PCs[:, :K])
    del Z, U
    print("[PCA 参照] 完成", flush=True)

    n_runs = 0
    for d in sorted((EXT / "runs" / scenario).glob("*/K*_s*")):
        K, seed = int(d.name.split("_s")[0][1:]), int(d.name.split("_s")[1])
        if K not in KS or not (d / "check.json").exists() or (MAX_RUNS and n_runs >= MAX_RUNS):
            continue
        meta_run = dict(method=d.parent.name, scenario=scenario, K=K, seed=seed)
        W = pd.read_csv(d / "W.tsv.gz", sep="\t", index_col=0)
        sigs = s05.nmf_signatures(W, "specificity")
        if (d / "H.tsv.gz").exists():
            H = pd.read_csv(d / "H.tsv.gz", sep="\t", index_col=0).T.loc[cells].to_numpy(dtype=float)
            tot = H.sum(axis=1, keepdims=True)
            record(meta_run, "Hn", np.divide(H, tot, out=np.zeros_like(H), where=tot > 0), sigs)
            record(meta_run, "H", H, sigs)
        record(meta_run, "S-spec", activity(sigs), sigs)
        n_runs += 1
        if n_runs % 50 == 0:
            print(f"  已处理 {n_runs} 个运行", flush=True)
    for f in sorted((EXT / "runs" / scenario).glob("GeneNMF*/seed*/n*/metasigs.csv")):       # GeneNMF：只有签名
        K, seed = int(f.parent.name[1:]), int(f.parent.parent.name[4:])
        sigs = pd.read_csv(f).dropna(axis=1, how="all")
        if K in KS and sigs.shape[1] >= 2:
            record(dict(method=f.parent.parent.parent.name, scenario=scenario, K=K, seed=seed), "S-native", activity(sigs), sigs)
            n_runs += 1

    pd.DataFrame(rows).to_csv(out / "detect_long.tsv", sep="\t", index=False)
    print(f"[完成] {n_runs} 个运行 → {out}")


if __name__ == "__main__":
    main()
