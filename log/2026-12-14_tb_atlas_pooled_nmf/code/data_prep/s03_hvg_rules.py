"""
s03_hvg_rules.py —— 基因空间诊断：同一批细胞、换不同的候选基因集合和 HVG 规则，看已知标记基因能否进入输入（12-14，Claude）

背景：12-13 试算发现当前输入漏掉了 MKI67/TOP2A、GC B、NK、Th17 等标记，而 CanSig 线没有这个问题。
这里把"候选基因集合"和"HVG 规则"两个因素拆开测：

候选基因集合
  U53   53 个来源都测到的基因（当前主场景，12,498 个）
  Uused 本区室实际用到的 37 个来源都测到的基因
  Ume   每个来源只在自己测到的基因上参与排名（不要求所有来源都测到；未测到的来源不投票）
HVG 规则（每个都选 4000 个）
  R0  当前规则：每个来源内 log1p(CP10k) 的方差排名 → 按"进入前 4000 的来源数"、再按名次中位数
  R1  scanpy flavor='seurat'，batch_key=source（归一化离散度；按进入 HVG 的批次数、再按平均归一化离散度排序）
  R2  scanpy flavor='seurat'，batch_key=sample（CanSig 的做法：批次 = 样本）
  R3  scanpy flavor='seurat_v3'（计数），batch_key=source
  R4  scanpy flavor='seurat'，不分批次（合并在一起）
输出 reports/gene_space/<区室>_hvg_rules.tsv（每个规则 × 每个参照集的覆盖）、<区室>_marker_ranks.tsv（关键标记在各规则下的名次）、
     <区室>_marker_stats.tsv（关键标记的检出来源数、检出细胞比例）
用法：python -I s03_hvg_rules.py <TNK|BPlasma>
"""
import sys, json, time
from pathlib import Path
import numpy as np
import pandas as pd
import scipy.sparse as sp
import zarr
import anndata as ad
import scanpy as sc

sys.path.insert(0, str(Path(__file__).parent))
sys.path.insert(0, str(Path(__file__).parent.parent / "analysis"))
from zr import V1
from s02_reference_sets import sets_for

ROOT = Path("<NMFBENCH_ROOT>/tb_atlas")
OUT = ROOT / "reports/gene_space"; OUT.mkdir(parents=True, exist_ok=True)
N = 4000; MIN_CELLS_SOURCE = 200; BLOCK = 100_000
comp = sys.argv[1]
scen = {"TNK": "tnk_atlas", "BPlasma": "bplasma_atlas"}[comp]
tag = {"TNK": "tnk", "BPlasma": "b"}[comp]
KEY = ["MKI67", "TOP2A", "CENPF", "BIRC5", "UBE2C", "CDK1", "PCLAF", "RGS13", "LMO2", "AICDA", "MME", "GCSAM", "BCL6",
       "NCAM1", "NCR1", "KLRF1", "RORC", "SLC4A10", "IL17A", "FCRL4", "FCRL5", "ITGAX", "TBX21", "CXCL13", "CXCR5", "IL21",
       "FOXP3", "GZMK", "ISG15", "HSPA1A", "JCHAIN", "IGKC", "TRAC", "TRBC2", "XIST", "RPS4Y1"]
t0 = time.time()

meta = pd.read_csv(ROOT / "data/inputs" / scen / "cell_meta.tsv", sep="\t", index_col=0,
                   usecols=["cell", "v1_row", "source", "sample"])
sel = meta["v1_row"].to_numpy()
order = np.argsort(sel); sel_sorted = sel[order]
z = zarr.open_group(V1, mode="r", zarr_format=2)
genes = np.array([str(x) for x in z["var"]["_index"][:]])
so = json.loads(str(z["uns"]["source_order"][...]))
M = z["varm"]["measured_in_source"][:]
used = sorted(meta["source"].unique())
m_used = M[:, [so.index(s) for s in used]]
U53 = z["var"]["measured_in_all_sources"][:].astype(bool)
Uused = m_used.all(axis=1)
Uany = m_used.any(axis=1)
print(f"[基因] U53 {U53.sum()}，Uused（{len(used)} 个来源）{Uused.sum()}，至少一个来源测到 {Uany.sum()}", flush=True)

# 读计数：只取至少一个来源测到的基因
keep = np.flatnonzero(Uany)
indptr = z["X"]["indptr"][:]; ind = z["X"]["indices"]; dat = z["X"]["data"]
parts = []; n = len(indptr) - 1
for b0 in range(0, n, BLOCK):
    b1 = min(b0 + BLOCK, n)
    loc = sel_sorted[(sel_sorted >= b0) & (sel_sorted < b1)] - b0
    if len(loc) == 0:
        continue
    a, b = int(indptr[b0]), int(indptr[b1])
    blk = sp.csr_matrix((dat[a:b], ind[a:b], indptr[b0:b1 + 1] - a), shape=(b1 - b0, len(genes)))
    parts.append(blk[loc][:, keep].tocsr())
X = sp.vstack(parts, format="csr"); del parts
inv = np.empty_like(order); inv[order] = np.arange(len(order))
X = X[inv]                                  # 回到 cell_meta 的顺序
gk = genes[keep]; u53 = U53[keep]; uused = Uused[keep]; mk = m_used[keep]   # mk: 基因 × 来源 是否测到
print(f"[矩阵] {X.shape}，非零 {X.nnz}，{time.time()-t0:.0f} 秒", flush=True)

src = meta["source"].to_numpy(); smp = meta["sample"].to_numpy()
src_n = pd.Series(src).value_counts()
hvg_src = [s for s in used if src_n.get(s, 0) >= MIN_CELLS_SOURCE]

# 关键标记的描述统计：每个来源内检出细胞比例
det = {}
for s in used:
    m = np.flatnonzero(src == s)
    det[s] = np.asarray((X[m] > 0).mean(axis=0)).ravel()
D = pd.DataFrame(det, index=gk)
stats = []
for g in KEY:
    if g not in D.index:
        stats.append(dict(gene=g, in_any_source=False)); continue
    i = np.flatnonzero(gk == g)[0]
    stats.append(dict(gene=g, in_any_source=True, in_U53=bool(u53[i]), in_Uused=bool(uused[i]),
                      n_sources_measured=int(mk[i].sum()), n_sources_total=len(used),
                      overall_detect_frac=round(float((X[:, i] > 0).mean()), 4),
                      n_sources_detect_ge1pct=int((D.loc[g] >= 0.01).sum()),
                      median_detect_frac_in_measured=round(float(D.loc[g][mk[i]].median()), 4)))
pd.DataFrame(stats).to_csv(OUT / f"{tag}_marker_stats.tsv", sep="\t", index=False)

lib = np.asarray(X[:, u53].sum(axis=1)).ravel().astype(float)   # 与当前输入相同：U53 上的文库大小
exclude = np.array([bool(__import__("re").match(r"^(MT-|RPL|RPS|MRPL|MRPS)|^TR[ABGD][VDJ][0-9P]|^IG[HKL][VDJ][0-9]", g))
                    or g in {"XIST", "RPS4Y1", "DDX3Y", "UTY", "KDM5D", "EIF1AY", "USP9Y", "ZFY", "TSIX"} for g in gk])


def r0(universe, per_source_measured=False):
    """当前规则。per_source_measured=True 时，每个来源只在自己测到的基因上排名，名次中位数只在测到的来源上算。"""
    Y = (sp.diags(1e4 / lib) @ X).tocsr(); Y.data = np.log1p(Y.data)
    elig = universe & ~exclude
    ntop = np.zeros(len(gk)); ranks = np.full((len(hvg_src), len(gk)), np.nan)
    for j, s in enumerate(hvg_src):
        m = np.flatnonzero(src == s); Ys = Y[m]
        mu = np.asarray(Ys.mean(0)).ravel(); v = np.asarray(Ys.multiply(Ys).mean(0)).ravel() - mu ** 2
        d = np.asarray((X[m] > 0).sum(0)).ravel()
        ok = elig & (d >= 3)
        if per_source_measured:
            ok &= mk[:, used.index(s)]
        v = np.where(ok, v, -np.inf)
        o = np.argsort(-v, kind="stable"); rk = np.empty(len(gk)); rk[o] = np.arange(1, len(gk) + 1)
        rk[~ok] = np.nan if per_source_measured else len(gk) + 1
        ranks[j] = rk; ntop += np.nan_to_num(rk, nan=np.inf) <= N
    med = np.nanmedian(ranks, axis=0)
    score = pd.DataFrame({"ntop": ntop, "med": med}, index=gk)[elig]
    return score.sort_values(["ntop", "med"], ascending=[False, True]).index[:N], score


def scanpy_rule(universe, flavor, batch):
    gi = np.flatnonzero(universe & ~exclude)
    A = ad.AnnData(X[:, gi].astype(np.float32), obs=pd.DataFrame({"source": src, "sample": smp}, index=meta.index),
                   var=pd.DataFrame(index=gk[gi]))
    if flavor == "seurat_v3":
        if batch:   # seurat_v3 的每个批次至少要几个细胞
            vc = A.obs[batch].value_counts(); A = A[A.obs[batch].isin(vc[vc >= 50].index)].copy()
        h = sc.pp.highly_variable_genes(A, n_top_genes=N, flavor="seurat_v3", batch_key=batch, inplace=False)
    else:
        A.X = sp.diags(1e4 / lib) @ A.X; A.X = A.X.tocsr(); sc.pp.log1p(A)
        if batch:
            vc = A.obs[batch].value_counts(); A = A[A.obs[batch].isin(vc[vc >= 20].index)].copy()
        h = sc.pp.highly_variable_genes(A, n_top_genes=N, flavor="seurat", batch_key=batch, inplace=False)
    h.index = A.var_names
    return h.index[h["highly_variable"].to_numpy()], h


rules = {}
rules["R0_U53_current"], _ = r0(u53)
rules["R0_Uused"], _ = r0(uused)
rules["R0_Ume"], _ = r0(np.ones(len(gk), bool), per_source_measured=True)
print(f"[R0] 完成，{time.time()-t0:.0f} 秒", flush=True)
for name, (flavor, batch, U) in {"R1_seurat_bySource_U53": ("seurat", "source", u53),
                                  "R2_seurat_bySample_U53": ("seurat", "sample", u53),
                                  "R3_seuratv3_bySource_U53": ("seurat_v3", "source", u53),
                                  "R4_seurat_pooled_U53": ("seurat", None, u53),
                                  "R1_seurat_bySource_Uused": ("seurat", "source", uused)}.items():
    try:
        rules[name], _ = scanpy_rule(U, flavor, batch)
    except Exception as e:      # 记录失败的规则，不让整个诊断中断
        print(f"[{name}] 失败：{e}", flush=True); continue
    print(f"[{name}] 完成，{time.time()-t0:.0f} 秒", flush=True)

cur = set((ROOT / "data/inputs" / scen / "genes.txt").read_text().split())
ref = sets_for(tag)
rows = []
for name, hv in rules.items():
    hv = set(hv)
    r = dict(rule=name, n=len(hv), overlap_with_current_input=len(hv & cur))
    for k, (c, srcd, g) in ref.items():
        r[k] = f"{len(hv & set(g))}/{len(g)}"
    r["KEY_markers_in"] = ",".join(g for g in KEY if g in hv)
    rows.append(r)
pd.DataFrame(rows).to_csv(OUT / f"{tag}_hvg_rules.tsv", sep="\t", index=False)
pd.DataFrame({name: [g in set(hv) for g in KEY] for name, hv in rules.items()}, index=KEY).to_csv(OUT / f"{tag}_marker_in_hvg.tsv", sep="\t")
for name, hv in rules.items():
    (OUT / f"{tag}_{name}_genes.txt").write_text("\n".join(sorted(hv)) + "\n")
print(f"[完成] {time.time()-t0:.0f} 秒")
