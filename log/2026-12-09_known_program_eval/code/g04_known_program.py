"""
g04_known_program.py —— 扰动数据上的"已知程序"评价：受了某种扰动的细胞会表现出已知的程序，各方法找到它的可能性有多大

【来源】用户 2026-12-09 提出的思路（原话）："比如在某个 IFN 的干扰下，细胞会表现出 IFN 的程序，在 NMF 算法下评价这些算法
发现这个已知程序的可能性"；并决定"先改用 Frangieh 2021"，已知程序按"数据库、实验自己的差异基因、Jiang 作者基因表三种并列报告"。
除这两条外，本脚本的具体做法和所有数值都是 Claude 定的，未经用户逐项确认。

和 g01 / g02 的区别
-------------------
g01、g02 的真值是实验设计（剂量、时间、是否敲低），直接和程序的使用度算相关。
这里的真值是一个"已知程序"的基因签名，评分走 CanSig 的口径：
  已知签名 → 给每个细胞打分（scanpy score_genes，全部基因）；方法的每个程序取前 50 个基因（按特异性）→ 同样打分；
  两组打分之间算 Spearman 相关；再用 CanSig 的得分公式（eval.get_score）。
所以这里和 CanSig 数据上的评分只有真值不同，评分函数相同。剂量 / 时间的相关（g01、g02）保留作补充读数。

已知程序的三种来源（并列，各算各的）
------------------------------------
  db     MSigDB Hallmark 的对应基因集（与本数据无关）。Hallmark 没有顺序，所以用集合里在数据中存在的全部基因，不截到 50 个；
         注意 Spectra 用 Hallmark 当先验，db 来源对它是循环论证。
  de     实验自己的差异基因：程序"开着"的细胞对"关着"的细胞，表达上调最强的 50 个基因（全部基因里挑，样本内相关）。
         与任何分解方法无关，但一种处理引起的所有变化（主响应、应激、周期）会混在一起。
  jiang  Jiang 2025 作者给的通路基因表（Pathway_genelist.rds）。名字里的 _down 指"敲除通路调控因子后下降"的基因，
         也就是配体诱导的基因，所以取 <通路>_program1_down 的前 50 个。它由 6 个细胞系的敲除效应用 MultiCCA 得到，不是 NMF；
         对 Jiang 自己的场景它来自同一批数据，对 Frangieh、Cook 是外部签名。

每个已知程序都带一个"设计对比"（开着的细胞 对 关着的细胞），用途有二：定义 de 来源的差异基因；筛查真值
（已知程序的打分在对比的两组之间分不开时，找不到它不能算方法的失败）。

读数
----
  r_best     与已知程序打分相关最高的那个程序的相关值（样本内 Spearman；单样本场景就是普通的 Spearman）
  tau        命中阈值：从输入的 4000 个高变基因里随机抽 50 个基因当作"随机程序"，抽 N_NULL 个；
             每次取 K 个随机程序里最高的相关，重复 N_DRAWS 次，取 95% 分位数
  hit_cell   r_best ≥ tau
  ov / p_ov  该程序前 50 个基因与已知程序基因的重合数，及超几何检验的 p 值（全集 = 输入的高变基因）
  hit_gene   p_ov < P_GENE
  detected   hit_cell 且 hit_gene。"检出概率" = 同一方法的各次运行（K × 种子）里 detected 的比例
  sep_best   该程序的打分在设计对比两组之间的样本内相关（带符号）：程序是否真的随扰动开关
  extra_*    场景专有的附加对比（Frangieh：加了 IFNγ 但通路被敲除的细胞，程序应当是关着的）
  cansig_code / cansig_formula   CanSig 的两种得分（每个来源各算一次，真值 = 该来源下各通路的主签名）；
  cansig_adj = (得分 − 随机程序的平均得分) / (1 − 随机程序的平均得分)
  视图：S-spec 是主视图（与 CanSig 相同）；Hn（方法自己的使用度，每个细胞除以使用度之和）只记相关，作参考。

用法：python -I g04_known_program.py <场景>
输出：reports/known_program/<场景>/{truths.tsv, truth_genes.tsv, null_tau.tsv, detect_long.tsv, score_long.tsv}
"""
import os
import sys
import pathlib

import numpy as np
import pandas as pd
import scanpy as sc
from scipy.stats import hypergeom

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "analysis"))
import s05_cansig_score as s05
import g02_perturb_detect as g02

ROOT = s05.ROOT
EXT = ROOT / "ext_pilot"
KS = list(range(2, 13))
SIG_SIZE = 50
N_NULL = 1000            # 随机基因集的个数
N_DRAWS = 1000           # 构造最大统计量零分布时重复抽取的次数
HIT_QUANTILE = 0.95
P_GENE = 0.01            # 基因重合的超几何 p 值门槛
SEP_MIN = 0.30           # 真值筛查：已知程序打分与设计对比的相关不低于它才算"可评"（与 g02 的 EFFECT_MIN 相同）
MAX_RUNS = int(os.environ.get("G04_MAX_RUNS", "0"))
OUT_NAME = os.environ.get("G04_OUT", "known_program")

H_IFNG, H_IFNA = "HALLMARK_INTERFERON_GAMMA_RESPONSE", "HALLMARK_INTERFERON_ALPHA_RESPONSE"
H_TNFA, H_TGFB, H_EMT = "HALLMARK_TNFA_SIGNALING_VIA_NFKB", "HALLMARK_TGF_BETA_SIGNALING", "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION"
H_P53, H_UPR = "HALLMARK_P53_PATHWAY", "HALLMARK_UNFOLDED_PROTEIN_RESPONSE"
# 每条通路：db = Hallmark 基因集（第一个是主签名），jiang = 作者基因表（第一个是主签名）
PATHWAY = {
    "IFNG": dict(db=[H_IFNG, H_IFNA], jiang=["IFNG_program1_down"]),
    "IFNB": dict(db=[H_IFNA, H_IFNG], jiang=["IFNB_program1_down"]),
    "TNFA": dict(db=[H_TNFA], jiang=["TNFA_program1_down"]),
    "TGFB": dict(db=[H_TGFB, H_EMT], jiang=["TGFB1_program1_down"]),
    "P53": dict(db=[H_P53], jiang=[]),
    "UPR": dict(db=[H_UPR], jiang=[]),
    "none": dict(db=[], jiang=[]),               # 没有对应的数据库签名：只有 de 来源
}


# ---------------------------------------------------------------- 各场景的设计对比
def designs(scenario, meta, Xh, hvg, rng, out):
    """返回列表，每项：name、pathway、on / off（布尔数组，全部细胞）、extra（附加对比：名字 → (组 1, 组 0)）。"""
    D = []
    if scenario.startswith("frangieh"):
        ifn = (meta.cond_condition == "IFNG").to_numpy()
        ko = (meta.cond_class == "ifn_pathway_ko").to_numpy()
        D.append(dict(name="IFNG_stim", pathway="IFNG", on=ifn & ~ko, off=~ifn,
                      extra={"intact_vs_ko_in_stim": (ifn & ~ko, ifn & ko),      # 都加了 IFNγ：通路完整 对 通路被敲除（应为正）
                             "ko_stim_vs_control": (ifn & ko, ~ifn)}))           # 通路被敲除但加了 IFNγ 对 没加（真正的 IFN 程序应接近 0）
    elif scenario.startswith("cook"):
        late = meta.cond_time.isin(g02.COOK_LATE).to_numpy()
        zero = (meta.cond_time == "0d").to_numpy()
        for t, p in (("TGFB1", "TGFB"), ("TNF", "TNFA"), ("EGF", "none")):
            is_t = (meta.cond_treatment == t).to_numpy()
            D.append(dict(name=f"{t}_treated", pathway=p, on=is_t & late, off=is_t & zero, extra={}))   # 处理 1–7 天 对 同一处理的 0 天
    elif scenario.startswith("sciplex2"):
        dose = meta.cond_dose.to_numpy(dtype=float)
        for d, p in (("Nutlin", "P53"), ("SAHA", "none"), ("Dex", "none"), ("BMS", "none")):
            is_d = (meta.cond_drug == d).to_numpy()
            D.append(dict(name=f"{d}_high", pathway=p, on=is_d & (dose >= 10), off=is_d & (dose == 0), extra={}))   # 最高三个剂量 对 该药的溶剂对照
    elif scenario.startswith("mixseq"):
        ctrl = (meta.cond_drug == "control").to_numpy()
        for d, p in (("Idasanutlin", "P53"), ("Bortezomib", "UPR"), ("Trametinib", "none")):
            for h in sorted(meta.cond_time_h.unique()):
                at = (meta.cond_time_h == h).to_numpy()
                D.append(dict(name=f"{d}_{h}h", pathway=p, on=at & (meta.cond_drug == d).to_numpy(), off=at & ctrl, extra={}))
    elif scenario.startswith("jiang"):
        p = {"jiang_ifng": "IFNG", "jiang_ifnb": "IFNB", "jiang_tnfa": "TNFA", "jiang_tgfb": "TGFB"}[scenario]
        tg, smp = meta.cond_target_gene.to_numpy(), meta["sample"].to_numpy()
        eff = []                                    # 有效靶点：与 g02 相同的筛查（敲除 对 非靶向对照 的上限 ≥ EFFECT_MIN）
        for g in sorted(set(tg) - {"NT"}):
            t = g02.Truth(f"KO_{g}", "response", np.isin(tg, [g, "NT"]), tg == g, smp, rng)
            if t.n_samples and t.supervised(Xh, hvg) >= g02.EFFECT_MIN:
                eff.append(g)
        (out / "jiang_effective_targets.txt").write_text("\n".join(eff) + "\n")
        print(f"[Jiang] 有效靶点 {eff}", flush=True)
        off = np.isin(tg, eff)
        D.append(dict(name=f"{p}_pathway_intact", pathway=p, on=tg == "NT", off=off,       # 都加了配体：非靶向对照 对 通路被敲除
                      extra={"rest_vs_off": (~off & (tg != "NT"), off)}))                 # 无效靶点的细胞：通路照常开着（应为正）
    else:
        raise ValueError(f"还没有为 {scenario} 定义已知程序")
    return D


def within_corr(t, A, codes):
    """t（n）与 A（n × p）各列的样本内 Spearman 相关。"""
    A = np.asarray(A, dtype=float)
    A = A[:, None] if A.ndim == 1 else A
    return g02.corr_within(g02.ranks_within(t, codes), g02.ranks_within(A, codes), codes)


def cansig_scores(R, Rtt):
    """CanSig 的两种得分。R：程序 × 真值 的相关；Rtt：真值 × 真值 的相关。只有一个真值时惩罚项为 0。
    code 口径抄自 CanSig eval.get_score（贪心一对一）；formula 口径同 s05.formula_score（每个真值取相关最高的程序）。"""
    R, Rtt = np.clip(R, 0, None), np.clip(Rtt, 0, None)
    K, m = R.shape
    C = np.zeros((K, m))
    for j in range(m):
        o = [x for x in range(m) if x != j]
        pen = np.maximum(0, R[:, o] - Rtt[j, o][None, :]).max(axis=1) if o else 0.0
        C[:, j] = np.maximum(0, R[:, j] - pen)
    formula = float(np.mean([C[int(R[:, j].argmax()), j] for j in range(m)]))
    code, C2 = 0.0, C.copy()
    for _ in range(min(m, K)):
        i, j = np.unravel_index(np.argmax(C2), C2.shape)
        code += C2[i, j]; C2[i, :] = -1; C2[:, j] = -1
    return code / m, formula


def main():
    scenario = sys.argv[1]
    out = ROOT / "reports" / OUT_NAME / scenario
    out.mkdir(parents=True, exist_ok=True)
    inp = EXT / "data/inputs" / scenario
    cells = (inp / "cells.txt").read_text().split()
    hvg = np.array((inp / "genes.txt").read_text().split())
    meta = pd.read_csv(inp / "cell_meta.tsv", sep="\t", index_col=0).loc[cells]
    adata = sc.read_h5ad(EXT / "data/preprocessed" / f"{scenario}.h5ad")[cells].copy()      # X：对数归一化，全部基因
    base_cols = list(adata.obs.columns)
    all_genes = np.array(adata.var_names)
    codes_all = pd.factorize(meta["sample"].to_numpy())[0]
    Xh = adata[:, hvg].X
    Xh = np.asarray(Xh.todense() if hasattr(Xh, "todense") else Xh, dtype=np.float32)
    rng = np.random.default_rng(0)

    # 打分：与 scanpy.tl.score_genes（1.11.5，默认参数）逐步相同，只是把"每个基因的平均表达和分箱"提前算一次。
    # scanpy 每次调用都要重算全部基因的平均表达，上千个基因集时很慢。下面先用 3 个基因集核对两者结果一致。
    Xc = adata.X.tocsc()
    var = adata.var_names
    pool = var.astype("string")
    obs_avg = pd.Series(np.asarray(Xc.sum(axis=0, dtype="float64")).ravel() / adata.n_obs, index=pool)
    obs_avg = obs_avg[np.isfinite(obs_avg)]
    obs_cut = obs_avg.rank(method="min") // int(np.round(len(obs_avg) / (25 - 1)))

    def score_one(gene_list):
        np.random.seed(0)
        gl = pd.Index(gene_list).intersection(var)
        control = pd.Index([], dtype="string")
        for cut in np.unique(obs_cut.loc[gl]):
            r = obs_cut[obs_cut == cut].index
            if 50 < len(r):
                r = r.to_series().sample(50).index
            control = control.union(r.difference(gl))
        mean = lambda g: np.asarray(Xc[:, var.get_indexer(g)].sum(axis=1, dtype="float64")).ravel() / len(g)
        return mean(gl) - mean(control)

    def score_sets(gene_sets):
        """基因集的列表 → 细胞 × 基因集 的打分（CanSig 的做法：score_genes）。"""
        return np.column_stack([score_one(list(gs)) for gs in gene_sets])

    chk = []
    for gs in ([str(g) for g in rng.choice(hvg, size=SIG_SIZE, replace=False)], list(hvg[:SIG_SIZE]), list(all_genes[::400])):
        sc.tl.score_genes(adata, gene_list=gs, score_name="_chk")
        chk.append(float(np.abs(adata.obs["_chk"].to_numpy(dtype=float) - score_one(gs)).max()))
    adata.obs = adata.obs[base_cols]
    # 对照基因完全相同；数值差别来自 scanpy 内部按 float32 累加（已核实），量级 1e-5，不影响秩相关
    assert max(chk) < 1e-3, f"快速打分与 scanpy score_genes 不一致：最大差 {max(chk)}"
    print(f"[核对] 快速打分与 scanpy score_genes 一致（3 个基因集，最大差 {max(chk):.1e}）", flush=True)

    # ---------- 已知程序
    hall = pd.read_csv(EXT / "data/priors/msigdb_hallmark_human_2025.1.tsv", sep="\t")
    hall = {k: [g.replace("_", "-") for g in v] for k, v in hall.groupby("gs_name")["gene_symbol"]}
    jl = pd.read_csv(EXT / "data/priors/jiang2025_author_genelists.tsv", sep="\t")
    jl = {k: [g.replace("_", "-") for g in v.sort_values("rank")["gene"]] for k, v in jl[jl.file == "Pathway_genelist.rds"].groupby("list")}
    present = set(all_genes)
    X_all = adata.X.tocsr() if hasattr(adata.X, "tocsr") else adata.X

    def de_up(on, off):
        """开着 对 关着：每个基因的表达与 0/1 的样本内 Pearson 相关，取最高的 50 个（按相关从高到低）。"""
        i = np.flatnonzero(on | off)
        y, c = on[i].astype(float), codes_all[i]
        keep = np.zeros(len(i), bool)
        for s in np.unique(c):                        # 只用两组都有细胞的样本
            k = c == s
            if 0 < y[k].sum() < k.sum():
                keep |= k
        i, y, c = i[keep], y[keep], c[keep]
        Xs = X_all[i]
        Xs = np.asarray(Xs.todense() if hasattr(Xs, "todense") else Xs, dtype=np.float32)
        zy = g02.z_within(y, c)[:, 0]
        r = np.zeros(Xs.shape[1])
        C = np.zeros_like(Xs)
        for s in np.unique(c):
            k = c == s
            C[k] = Xs[k] - Xs[k].mean(axis=0)
        sd = C.std(axis=0)
        r = np.divide(C.T @ zy / len(zy), sd, out=np.zeros(Xs.shape[1]), where=sd > 0)
        order = np.argsort(-r)[:SIG_SIZE]
        return list(all_genes[order]), r[order]

    T = []                                            # 每个真值：design、source、name、primary、genes
    for d in designs(scenario, meta, Xh, hvg, rng, out):
        cfg = PATHWAY[d["pathway"]]
        genes, r = de_up(d["on"], d["off"])
        T.append(dict(design=d, source="de", name=f"{d['name']}|de", primary=True, genes=genes, note=f"相关 {r[0]:.2f}–{r[-1]:.2f}"))
        for i, h in enumerate(cfg["db"]):
            T.append(dict(design=d, source="db", name=f"{d['name']}|{h}", primary=i == 0, genes=[g for g in hall[h] if g in present],
                          note=f"集合共 {len(hall[h])} 个基因"))
        for i, j in enumerate(cfg["jiang"]):
            T.append(dict(design=d, source="jiang", name=f"{d['name']}|{j}", primary=i == 0, genes=[g for g in jl[j] if g in present][:SIG_SIZE],
                          note=f"表中共 {len(jl[j])} 个基因，取数据中存在的前 {SIG_SIZE} 个"))
    TS = score_sets([t["genes"] for t in T])           # 细胞 × 真值
    hv = set(hvg)
    for k, t in enumerate(T):
        d = t["design"]
        i = d["on"] | d["off"]
        t["score"] = TS[:, k]
        t["sep"] = float(within_corr(d["on"][i].astype(float), TS[i, k], codes_all[i])[0])
        t["genes_hvg"] = set(t["genes"]) & hv
        t["extra"] = {}                                # 已知程序自己的打分在附加对比上的读数：作为各程序 extra_* 的参照
        for name, (g1, g0) in d["extra"].items():
            e = g1 | g0
            t["extra"][f"truth_extra_{name}"] = float(within_corr(g1[e].astype(float), TS[e, k], codes_all[e])[0])
    m = len(T)
    Rtt = np.column_stack([within_corr(TS[:, k], TS, codes_all) for k in range(m)])       # 真值 × 真值

    # ---------- 零分布：随机基因集
    null_sets = [list(rng.choice(hvg, size=SIG_SIZE, replace=False)) for _ in range(N_NULL)]
    NS = score_sets(null_sets)
    R_null = np.vstack([within_corr(TS[:, k], NS, codes_all) for k in range(m)])          # 真值 × 随机程序
    sources = sorted({t["source"] for t in T})
    prim = {s: [k for k, t in enumerate(T) if t["source"] == s and t["primary"]] for s in sources}
    tau, mu0 = {}, {}
    for K in KS:
        draws = [rng.choice(N_NULL, size=K, replace=False) for _ in range(N_DRAWS)]
        tau[K] = np.quantile(np.array([np.clip(R_null[:, i], 0, None).max(axis=1) for i in draws]), HIT_QUANTILE, axis=0)
        for s in sources:
            sc_ = np.array([cansig_scores(R_null[np.ix_(prim[s], i)].T, Rtt[np.ix_(prim[s], prim[s])]) for i in draws[:300]])
            mu0[K, s] = sc_.mean(axis=0)               # (code, formula) 的随机水平
    pd.DataFrame([dict(scenario=scenario, truth=t["name"], K=K, tau=tau[K][k]) for k, t in enumerate(T) for K in KS]).to_csv(out / "null_tau.tsv", sep="\t", index=False)

    pd.DataFrame([dict(scenario=scenario, truth=t["name"], design=t["design"]["name"], pathway=t["design"]["pathway"], source=t["source"],
                       primary=t["primary"], n_genes=len(t["genes"]), n_genes_in_hvg=len(t["genes_hvg"]),
                       n_on=int(t["design"]["on"].sum()), n_off=int(t["design"]["off"].sum()), sep=t["sep"], evaluable=t["sep"] >= SEP_MIN,
                       null_mean_r=float(np.clip(R_null[k], 0, None).mean()), tau_K5=tau[5][k], tau_K10=tau[10][k], **t["extra"], note=t["note"])
                  for k, t in enumerate(T)]).to_csv(out / "truths.tsv", sep="\t", index=False)
    pd.DataFrame([dict(truth=t["name"], rank=i + 1, gene=g, in_hvg=g in hv) for t in T for i, g in enumerate(t["genes"])]).to_csv(out / "truth_genes.tsv", sep="\t", index=False)
    pd.DataFrame(Rtt, index=[t["name"] for t in T], columns=[t["name"] for t in T]).to_csv(out / "truth_truth_corr.tsv", sep="\t")
    print(f"[真值] {scenario}：" + "；".join(f"{t['name']}(sep {t['sep']:.2f}, HVG 内 {len(t['genes_hvg'])})" for t in T), flush=True)

    # ---------- 逐个运行
    det, scr = [], []

    def record(run, sig_sets, A, Hn=None):
        K = A.shape[1]
        R = np.vstack([within_corr(TS[:, k], A, codes_all) for k in range(m)])            # 真值 × 程序
        RH = np.vstack([within_corr(TS[:, k], Hn, codes_all) for k in range(m)]) if Hn is not None else None
        tk = tau[min(max(K, KS[0]), KS[-1])]
        for k, t in enumerate(T):
            j = int(R[k].argmax())
            ov = [len(s & t["genes_hvg"]) for s in sig_sets]
            p = float(hypergeom.sf(ov[j] - 1, len(hvg), len(t["genes_hvg"]), len(sig_sets[j]))) if t["genes_hvg"] else 1.0
            d = t["design"]
            i = d["on"] | d["off"]
            row = dict(**run, truth=t["name"], design=d["name"], source=t["source"], primary=t["primary"], n_programs=K,
                       r_best=float(R[k, j]), tau=float(tk[k]), hit_cell=bool(R[k, j] >= tk[k]), best_program=j + 1,
                       ov=ov[j], p_ov=p, hit_gene=p < P_GENE, ov_max=max(ov), ov_max_is_best=int(np.argmax(ov)) == j,
                       sep_best=float(within_corr(d["on"][i].astype(float), A[i, j], codes_all[i])[0]))
            row["detected"] = row["hit_cell"] and row["hit_gene"]
            for name, (g1, g0) in d["extra"].items():
                e = g1 | g0
                row[f"extra_{name}"] = float(within_corr(g1[e].astype(float), A[e, j], codes_all[e])[0])
            if RH is not None:
                jh = int(RH[k].argmax())
                row.update(rH_best=float(RH[k, jh]), rH_same_program=jh == j)
            det.append(row)
        for s in sources:
            code, formula = cansig_scores(R[prim[s]].T, Rtt[np.ix_(prim[s], prim[s])])
            c0, f0 = mu0[min(max(K, KS[0]), KS[-1]), s]
            scr.append(dict(**run, source=s, n_truths=len(prim[s]), n_programs=K, cansig_code=code, cansig_formula=formula,
                            cansig_code_adj=(code - c0) / (1 - c0), cansig_formula_adj=(formula - f0) / (1 - f0)))

    n_runs = 0
    for d in sorted((EXT / "runs" / scenario).glob("*/K*_s*")):
        K, seed = int(d.name.split("_s")[0][1:]), int(d.name.split("_s")[1])
        if K not in KS or not (d / "check.json").exists() or (MAX_RUNS and n_runs >= MAX_RUNS):
            continue
        run = dict(method=d.parent.name, scenario=scenario, K=K, seed=seed)
        W = pd.read_csv(d / "W.tsv.gz", sep="\t", index_col=0)
        sigs = s05.nmf_signatures(W, "specificity")
        sets = [list(sigs[c].dropna().values[:SIG_SIZE]) for c in sigs.columns]
        Hn = None
        if (d / "H.tsv.gz").exists():
            H = pd.read_csv(d / "H.tsv.gz", sep="\t", index_col=0).T.loc[cells].to_numpy(dtype=float)
            tot = H.sum(axis=1, keepdims=True)
            Hn = np.divide(H, tot, out=np.zeros_like(H), where=tot > 0)
        record(run, [set(s) for s in sets], score_sets(sets), Hn)
        n_runs += 1
        if n_runs % 50 == 0:
            print(f"  已处理 {n_runs} 个运行", flush=True)
    for f in sorted((EXT / "runs" / scenario).glob("GeneNMF*/seed*/n*/metasigs.csv")):       # GeneNMF：只有签名
        K, seed = int(f.parent.name[1:]), int(f.parent.parent.name[4:])
        sigs = pd.read_csv(f).dropna(axis=1, how="all")
        if K in KS and sigs.shape[1] >= 2:
            sets = [[g for g in sigs[c].dropna().values[:SIG_SIZE] if g in present] for c in sigs.columns]
            sets = [s for s in sets if s]
            record(dict(method=f.parent.parent.parent.name, scenario=scenario, K=K, seed=seed), [set(s) for s in sets], score_sets(sets))
            n_runs += 1

    pd.DataFrame(det).to_csv(out / "detect_long.tsv", sep="\t", index=False)
    pd.DataFrame(scr).to_csv(out / "score_long.tsv", sep="\t", index=False)
    print(f"[完成] {n_runs} 个运行 → {out}")


if __name__ == "__main__":
    main()
