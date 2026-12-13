"""
s01_build_inputs.py —— 为全量 T/NK 和 B/浆细胞的"合并分解"准备所有方法共用的输入矩阵

做法对应 CanSig 第二轮的 s02_make_inputs.py：所有方法共用同一批细胞、同一份 4000 个 HVG、同一份文库大小。

细胞（用户 2026-12-08 决定：用全部细胞，包含 12-03 划出的留出来源）
  - 来自 analysis-ready v1（只含肿瘤材料），身份用 V7 大类 legacy_major_celltype_v7，
    只取 legacy_strict_major_eligible_v7 == True 的细胞（与 TB盘点_v1 完全相同的规则）。
  - T/NK = Tcell + NK；B/浆细胞 = Bcell + Plasma。只有 37 个带 V7 注释的来源能进来。
  - 不做下采样，不设每样本细胞数下限或上限。

基因
  - 候选：53 个来源都测到的基因（var/measured_in_all_sources，12,498 个）。
  - 文库大小：这 12,498 个基因上的计数之和（与 T/B 逐样本线一致），列名沿用 library_size_allgenes。
  - 不进 HVG 的基因：线粒体、核糖体、性别基因；TCR 和 IG 的可变区（V/D/J）基因。
    场景 bplasma_atlas_noIG 另外去掉 IG 恒定区基因。
  - 4000 个 HVG 的选法（按来源分批，思路同 scanpy highly_variable_genes(batch_key=...)）：
      1. 每个细胞数 ≥ MIN_CELLS_SOURCE 的来源内：log1p(CP10k) 后算每个基因的方差；
         在该来源内检出细胞数 < 3 的基因不参与；按方差从大到小排名，取前 4000 个。
      2. 跨来源：先按"进入前 4000 的来源数"从多到少排，再按各来源名次的中位数从小到大排，取前 4000 个。
    这样大来源不会主导 HVG。
  - HVG 内计数全为 0 的细胞剔除并记数。

输出 data/inputs/<场景>/
  counts_cells_x_genes.h5   CSR（细胞 × 基因）：data / indices / indptr / shape，int32
                            （同一组数组按 CSC 解读就是 基因 × 细胞，R 端直接这样读）
  genes.txt / cells.txt     基因名、细胞名（细胞名 = "v1r" + v1 行号）
  cell_meta.tsv             每个细胞：v1 行号、来源、患者、样本、癌种、V7 大类、dev/heldout、采样部位、文库大小等
  hvg_table.tsv             全部候选基因的 HVG 排名依据
  excluded_genes.tsv        被规则排除的基因及原因
  per_source.tsv            每个来源的细胞数、样本数、患者数
  input_info.json           形状、非零数、规则、sha256

用法：python -I s01_build_inputs.py <TNK|BPlasma> [g30|dev]

变体 dev（用户 2026-12-14："另跑一轮"）：只用开发来源（source_split_tb_v1.tsv 的 dev），候选基因与主场景相同（53 个来源共有），
  HVG 只在开发来源的细胞上重新选；留出来源以后用来检验程序的泛化。

变体 g30（用户 2026-12-13 决定，另开场景 tnk_atlas_g30 / bplasma_atlas_g30）：
  - 去掉 7 个没有提供 IG/TCR 恒定区基因的来源（见 EXCLUDE_G30）。
  - 候选基因改为"剩下 30 个来源都测到的基因"（varm/measured_in_source，13,779 个），IG/TCR 恒定区基因因此回来；
    文库大小改为这批基因上的计数之和。其余规则（HVG 选法、排除规则、细胞规则）与主场景完全相同。
"""
import sys, json, re, hashlib, time, collections
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
import zarr
import h5py

sys.path.insert(0, str(Path(__file__).parent))
from zr import V1, CORE, cat, strs

ROOT = Path("<NMFBENCH_ROOT>/tb_atlas")
N_HVG = 4000
MIN_CELLS_SOURCE = 200     # 参与 HVG 排名的来源至少要有这么多细胞
BLOCK = 100_000            # 每次从 zarr 读这么多行

COMP = {"TNK": {"Tcell", "NK"}, "BPlasma": {"Bcell", "Plasma"}}
# 12-08 构建后发现：12,498 个共有基因里没有任何 IG、TCR、性别基因（它们没有在全部 53 个来源里测到），
# 所以原计划的 bplasma_atlas_noIG 与 bplasma_atlas 完全相同，已取消并删除；下面的排除规则对这批基因实际只命中线粒体/核糖体基因。
SCENARIOS = {"TNK": [("tnk_atlas", False)], "BPlasma": [("bplasma_atlas", False)]}
# g30 变体：这 7 个来源缺 IG/TCR 恒定区基因（前 5 个完全没有 TRAC/TRBC/IGKC/IGHG 等；后 2 个缺 TRBC1）。12-11 核对，12-13 用户决定去掉。
EXCLUDE_G30 = ["GSE138709", "GSE152048", "GSE155698", "GSE178481", "GSE179994", "GSE176031", "GSE178341"]

RE_MT_RP = re.compile(r"^(MT-|RPL|RPS|MRPL|MRPS)")
SEX = {"XIST", "RPS4Y1", "DDX3Y", "UTY", "KDM5D", "EIF1AY", "USP9Y", "ZFY", "TSIX"}
RE_TCR_VDJ = re.compile(r"^TR[ABGD][VDJ][0-9P]")
RE_IG_VDJ = re.compile(r"^IG[HKL][VDJ][0-9]")
RE_IG_CONST = re.compile(r"^(IGHM|IGHD|IGHE|IGHG[1-4]P?|IGHGP|IGHA[12]|IGKC|IGLC[1-7]|IGLL5)$")


def exclusion_reason(g, drop_ig_const):
    if RE_MT_RP.match(g): return "mito_ribo"
    if g in SEX: return "sex"
    if RE_TCR_VDJ.match(g): return "TCR_VDJ"
    if RE_IG_VDJ.match(g): return "IG_VDJ"
    if drop_ig_const and RE_IG_CONST.match(g): return "IG_constant"
    return ""


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 22), b""):
            h.update(block)
    return h.hexdigest()


CANSIG_MIN_CELLS_SAMPLE = 50   # Claude 定：对应 CanSig 删掉 G1 细胞 ≤ 50 的样本；小样本的细胞仍留在输入里，只是不参与 HVG 计算
CANSIG_RULE = ("CanSig rule (user decision 2026-12-14): X = log2(1 + counts/library*1e5) as in CanSig preprocessing; candidate genes "
               "detected in >= 0.1% of cells (CanSig min-cells filter) and not excluded (mt/ribo/sex/VDJ, same as main); "
               f"scanpy highly_variable_genes(flavor='seurat' default, n_top_genes={N_HVG}, batch_key='sample'); "
               f"samples with < {CANSIG_MIN_CELLS_SAMPLE} cells left out of the HVG computation only")


def cansig_hvg(X, lib, sample, eligible, det_all):
    """CanSig 的 HVG 规则（../cansig_pilot/data_prep/s01_preprocess_cansig.py 第 8、10 步和 subsample.py）。返回 (hvg 列号, 每个基因的 scanpy 输出)。"""
    import anndata as ad
    import scanpy as sc
    cand = eligible & (det_all >= 0.001 * X.shape[0])
    gi = np.flatnonzero(cand)
    vc = pd.Series(sample).value_counts()
    keep_cells = np.flatnonzero(np.isin(sample, vc[vc >= CANSIG_MIN_CELLS_SAMPLE].index))
    Y = (sp.diags(1e5 / lib[keep_cells]) @ X[keep_cells][:, gi]).tocsr().astype(np.float32)
    Y.data = np.log2(1 + Y.data)
    A = ad.AnnData(Y, obs=pd.DataFrame({"sample": sample[keep_cells]}, index=[str(i) for i in keep_cells]))
    A.var_names = [str(i) for i in gi]
    h = sc.pp.highly_variable_genes(A, n_top_genes=N_HVG, batch_key="sample", inplace=False)
    print(f"[HVG] CanSig 规则：候选 {len(gi)} 个基因（检出 ≥ 0.1% 且未排除），{len(keep_cells)} 个细胞、"
          f"{int((vc >= CANSIG_MIN_CELLS_SAMPLE).sum())} 个样本参与；选中 {int(h['highly_variable'].sum())} 个", flush=True)
    hv = gi[h["highly_variable"].to_numpy()]
    assert len(hv) == N_HVG, len(hv)
    extra = pd.DataFrame(index=np.arange(X.shape[1]), columns=["cansig_candidate", "means", "dispersions_norm",
                                                               "highly_variable_nbatches", "highly_variable_intersection"])
    extra["cansig_candidate"] = cand
    for c in ["means", "dispersions_norm", "highly_variable_nbatches", "highly_variable_intersection"]:
        if c in h.columns:
            extra.loc[gi, c] = h[c].to_numpy()
    return np.sort(hv), extra


def main():
    comp = sys.argv[1]
    variant = sys.argv[2] if len(sys.argv) > 2 else ""
    assert variant in ("", "g30", "dev", "g30s"), variant
    g30_cells = variant in ("g30", "g30s")   # g30s：细胞和候选基因与 g30 完全相同，只换 HVG 规则
    if variant:
        SCENARIOS[comp] = [(n + "_" + variant, d) for n, d in SCENARIOS[comp]]
    t0 = time.time()
    for name, _ in SCENARIOS[comp]:
        if (ROOT / "data/inputs" / name).exists():
            sys.exit(f"[停止] data/inputs/{name} 已存在，不覆盖。")

    # ---- 1) 选细胞（与 TB盘点_v1/code/tb_inventory.py 相同的规则）----
    st = strs(V1, "origin_store"); row, _ = cat(V1, "origin_native_row"); nm = strs(V1, "origin_cell_name")
    n = len(st)
    core = st == "pancancer_core_fullgene_v1.zarr"
    cidx = strs(CORE, "_index")
    assert (cidx[row[core]] == nm[core]).all(), "v1 与 V7 core 的细胞名不一致"
    major = np.full(n, "no_v7", dtype=object); elig = np.zeros(n, bool)
    major[core] = strs(CORE, "legacy_major_celltype_v7")[row[core]]
    elig[core] = np.array([str(x).lower() == "true" for x in strs(CORE, "legacy_strict_major_eligible_v7")[row[core]]])
    sel = np.flatnonzero(core & elig & np.isin(major, list(COMP[comp])))
    if g30_cells:
        src_sel = strs(V1, "source")[sel]
        n_before = len(sel)
        sel = sel[~np.isin(src_sel, EXCLUDE_G30)]
        print(f"[g30] 去掉 {len(EXCLUDE_G30)} 个缺 IG/TCR 恒定区的来源：{n_before} → {len(sel)} 个细胞", flush=True)
    print(f"[细胞] {comp}：{len(sel)} 个（v1 共 {n} 个，其中有 V7 的 {int(core.sum())} 个）", flush=True)

    fold = dict(l.split("\t")[0::3] for l in (Path(__file__).parent / "source_split_tb_v1.tsv").read_text().splitlines()[1:])
    if variant == "dev":
        # dev 变体（用户 2026-12-14："另跑一轮"）：只用 12-03 划出的开发来源；HVG 也只在开发来源上重新选，留出来源完全不参与
        src_sel = strs(V1, "source")[sel]
        n_before = len(sel)
        sel = sel[np.array([fold.get(x) == "dev" for x in src_sel])]
        print(f"[dev] 只保留开发来源：{n_before} → {len(sel)} 个细胞", flush=True)
    src_all = strs(V1, "source")
    meta = pd.DataFrame({
        "v1_row": sel,
        "source": src_all[sel],
        "patient": strs(V1, "patient_id")[sel],
        "sample_id": strs(V1, "sample_id")[sel],
        "cancer": strs(V1, "analysis_main")[sel],
        "major_v7": major[sel],
        "sampling_site": strs(V1, "sampling_site")[sel],
        "patient_id_rule": strs(V1, "patient_id_rule")[sel],
        "technology": strs(V1, "technology")[sel],
        "origin_cell_name": nm[sel],
    })
    meta["sample"] = meta["source"] + "|" + meta["patient"] + "|" + meta["sample_id"]   # 样本键（LIGER 等按来源分组，不用它）
    meta["fold_tb_v1"] = meta["source"].map(fold)
    assert meta["fold_tb_v1"].notna().all(), "有来源不在 source_split_tb_v1.tsv 里"
    meta.index = ["v1r" + str(i) for i in sel]

    # ---- 2) 读表达矩阵（只保留 53 个来源共有的基因）----
    z = zarr.open_group(V1, mode="r", zarr_format=2)
    vidx = np.array([str(x) for x in z["var"]["_index"][:]])
    if g30_cells:
        source_order = json.loads(str(z["uns"]["source_order"][...]))
        used = sorted(set(meta["source"]))
        meas = z["varm"]["measured_in_source"][:][:, [source_order.index(s) for s in used]]
        keep = np.flatnonzero(meas.all(axis=1))
        cand_rule = f"genes measured in all {len(used)} sources used (varm/measured_in_source; {len(keep)} genes)"
        must = {"TRAC", "TRBC1", "TRBC2", "IGKC", "IGHM", "IGHG1", "IGHA1", "JCHAIN"}
        assert must <= set(vidx[keep]), f"g30 候选基因缺 {must - set(vidx[keep])}"
    else:
        keep = np.flatnonzero(z["var"]["measured_in_all_sources"][:].astype(bool))
        cand_rule = "var/measured_in_all_sources (%d genes)" % len(keep)
    genes = vidx[keep]
    indptr = z["X"]["indptr"][:]; ind = z["X"]["indices"]; dat = z["X"]["data"]
    parts = []
    for b0 in range(0, n, BLOCK):
        b1 = min(b0 + BLOCK, n)
        loc = sel[(sel >= b0) & (sel < b1)] - b0
        if len(loc) == 0:
            continue
        a, b = int(indptr[b0]), int(indptr[b1])
        blk = sp.csr_matrix((dat[a:b], ind[a:b], indptr[b0:b1 + 1] - a), shape=(b1 - b0, len(vidx)))
        parts.append(blk[loc][:, keep].tocsr())
        print(f"  行 {b0}–{b1}：取 {len(loc)} 个细胞，累计 {time.time() - t0:.0f} 秒", flush=True)
    X = sp.vstack(parts, format="csr"); del parts
    X.eliminate_zeros(); X.sort_indices()
    assert X.shape == (len(sel), len(genes))
    assert X.data.min() > 0 and np.issubdtype(X.dtype, np.integer), "计数应为正整数"
    lib = np.asarray(X.sum(axis=1)).ravel().astype(np.int64)
    meta["library_size_allgenes"] = lib          # 12,498 个共有基因上的计数之和
    print(f"[矩阵] {X.shape[0]} 个细胞 × {X.shape[1]} 个共有基因，非零 {X.nnz}；文库大小中位数 {np.median(lib):.0f}", flush=True)
    assert lib.min() > 0

    # ---- 3) 每个来源内的基因方差排名（各场景共用，排除规则在后面分别套用）----
    Y = (sp.diags(1e4 / lib) @ X).tocsr(); Y.data = np.log1p(Y.data)
    src = meta["source"].to_numpy()
    src_sizes = collections.Counter(src)
    hvg_sources = sorted(s for s, c in src_sizes.items() if c >= MIN_CELLS_SOURCE)
    var_by_src, det_by_src = {}, {}
    for s in hvg_sources:
        m = np.flatnonzero(src == s); Ys = Y[m]
        mu = np.asarray(Ys.mean(0)).ravel()
        var_by_src[s] = np.asarray(Ys.multiply(Ys).mean(0)).ravel() - mu ** 2
        det_by_src[s] = np.asarray((X[m] > 0).sum(0)).ravel()
    del Y
    det_all = np.asarray((X > 0).sum(0)).ravel()
    print(f"[HVG] 参与排名的来源 {len(hvg_sources)} 个（细胞数 ≥ {MIN_CELLS_SOURCE}），其余 {len(src_sizes) - len(hvg_sources)} 个来源细胞太少不参与", flush=True)

    per_source = (meta.groupby("source").agg(n_cells=("v1_row", "size"), n_samples=("sample", "nunique"),
                                              n_patients=("patient", "nunique"), cancer=("cancer", lambda x: ",".join(sorted(set(x)))),
                                              fold_tb_v1=("fold_tb_v1", "first"),
                                              median_library_size=("library_size_allgenes", "median")).reset_index())
    per_source["in_hvg_ranking"] = per_source["source"].isin(hvg_sources)
    for lab in sorted(COMP[comp]):
        per_source[f"n_{lab}"] = per_source["source"].map(meta[meta["major_v7"] == lab].groupby("source").size()).fillna(0).astype(int)

    # ---- 4) 每个场景：套用排除规则 → 选 4000 个 HVG → 写出 ----
    for name, drop_ig_const in SCENARIOS[comp]:
        out = ROOT / "data/inputs" / name
        out.mkdir(parents=True)
        reason = np.array([exclusion_reason(g, drop_ig_const) for g in genes], dtype=object)
        eligible = reason == ""
        ntop = np.zeros(len(genes), int); ranks = []
        if variant == "g30s":
            hvg_idx, hvg_extra = cansig_hvg(X, lib, meta["sample"].to_numpy(), eligible, det_all)
            ntop[:] = -1; ranks = [np.full(len(genes), np.nan)]
        for s in (hvg_sources if variant != "g30s" else []):
            v = var_by_src[s].copy()
            v[~eligible | (det_by_src[s] < 3)] = -np.inf
            order = np.argsort(-v, kind="stable")
            rk = np.empty(len(genes)); rk[order] = np.arange(1, len(genes) + 1)
            rk[~np.isfinite(v)] = len(genes) + 1          # 该来源内不参与排名的基因：名次记为最后
            ranks.append(rk); ntop += (rk <= N_HVG)
        med_rank = np.median(np.vstack(ranks), axis=0)
        if variant != "g30s":
            key = np.lexsort((genes, med_rank, -ntop))        # 先 ntop 降序，再名次中位数升序，最后按基因名
            key = key[eligible[key] & (det_all[key] > 0)]
            hvg_idx = np.sort(key[:N_HVG])                    # 保持原来的基因顺序
        is_hvg = np.zeros(len(genes), bool); is_hvg[hvg_idx] = True
        ht = pd.DataFrame({"gene": genes, "is_hvg": is_hvg, "n_sources_in_top4000": ntop, "median_rank_across_sources": med_rank,
                           "n_cells_detected": det_all, "excluded_reason": reason})
        if variant == "g30s":   # 换成 scanpy 输出的排名依据（n_sources/median_rank 两列记为 -1 / NaN，不适用）
            ht = ht.drop(columns=["n_sources_in_top4000", "median_rank_across_sources"])
            for c in hvg_extra.columns:
                ht[c] = hvg_extra[c].to_numpy()
        ht.to_csv(out / "hvg_table.tsv", sep="\t", index=False)
        pd.DataFrame({"gene": genes[~eligible], "reason": reason[~eligible], "n_cells_detected": det_all[~eligible]}
                     ).to_csv(out / "excluded_genes.tsv", sep="\t", index=False)

        Xh = X[:, hvg_idx].tocsr()
        hvg_counts = np.asarray(Xh.sum(axis=1)).ravel()
        ok = hvg_counts > 0
        n_zero_cells = int((~ok).sum())
        Xh = Xh[ok]; Xh.sort_indices()
        m2 = meta[ok].copy(); m2["counts_in_hvg"] = hvg_counts[ok]
        zero_genes = int((np.asarray(Xh.sum(axis=0)).ravel() == 0).sum())
        print(f"[{name}] HVG {len(hvg_idx)} 个；HVG 内全零的细胞 {n_zero_cells} 个（已剔除）；全零的基因 {zero_genes} 个；"
              f"矩阵 {Xh.shape}，非零 {Xh.nnz}", flush=True)
        assert zero_genes == 0

        with h5py.File(out / "counts_cells_x_genes.h5", "w") as f:
            f.create_dataset("data", data=Xh.data.astype(np.int32), compression="gzip", compression_opts=1, chunks=True)
            f.create_dataset("indices", data=Xh.indices.astype(np.int32), compression="gzip", compression_opts=1, chunks=True)
            f.create_dataset("indptr", data=Xh.indptr.astype(np.int64), compression="gzip", compression_opts=1, chunks=True)
            f.create_dataset("shape", data=np.array(Xh.shape, dtype=np.int64))
            f.attrs["format"] = "CSR cells x genes; the same arrays read as CSC give genes x cells"
        (out / "genes.txt").write_text("\n".join(genes[hvg_idx]) + "\n")
        (out / "cells.txt").write_text("\n".join(m2.index) + "\n")
        m2.to_csv(out / "cell_meta.tsv", sep="\t", index_label="cell")
        ps = per_source.copy()
        ps["n_cells_in_input"] = ps["source"].map(m2.groupby("source").size()).fillna(0).astype(int)
        ps.to_csv(out / "per_source.tsv", sep="\t", index=False)

        info = dict(
            scenario=name, compartment=comp, built=time.strftime("%Y-%m-%dT%H:%M:%S%z"),
            source_zarr=V1, identity="legacy_major_celltype_v7 in %s, legacy_strict_major_eligible_v7 == True" % sorted(COMP[comp]),
            n_genes=int(Xh.shape[1]), n_cells=int(Xh.shape[0]), nnz=int(Xh.nnz),
            n_cells_selected=int(len(sel)), n_cells_dropped_zero_in_hvg=n_zero_cells,
            n_sources=int(m2["source"].nunique()), n_samples=int(m2["sample"].nunique()), n_patients=int(m2.groupby("source")["patient"].nunique().sum()),
            n_cancers=int(m2["cancer"].nunique()),
            cells_by_major=m2["major_v7"].value_counts().to_dict(), cells_by_fold=m2["fold_tb_v1"].value_counts().to_dict(),
            count_type="int32 counts as stored in analysis-ready v1 X", counts_are_integer=True,
            cells_rule="all strict-eligible cells, no per-sample minimum, no downsampling, held-out sources included (user decision 2026-12-08)"
                       + (f"; variant g30 drops sources {EXCLUDE_G30} (user decision 2026-12-13)" if variant == "g30" else "")
                       + ("; variant dev keeps only fold_tb_v1 == dev sources, HVG chosen on dev cells only (user decision 2026-12-14)" if variant == "dev" else "")
                       + (f"; variant g30s = g30 cells and candidate genes (drops {EXCLUDE_G30}) with the CanSig HVG rule (user decision 2026-12-14)" if variant == "g30s" else ""),
            candidate_genes=cand_rule,
            genes_rule=(f"batch-aware HVG by source: top {N_HVG} by (n sources in top {N_HVG} desc, median rank asc); "
                        f"sources with >= {MIN_CELLS_SOURCE} cells; variance of log1p(CP10k); gene needs >= 3 detected cells in a source")
                       if variant != "g30s" else CANSIG_RULE,
            n_sources_in_hvg_ranking=len(hvg_sources) if variant != "g30s" else None,
            excluded_from_hvg=dict(collections.Counter(reason[~eligible])),
            ig_constant_removed=bool(drop_ig_const),
            library_size_rule="sum of counts over the %d candidate genes (column library_size_allgenes)" % len(genes),
            library_size_median=float(np.median(m2["library_size_allgenes"])),
            counts_in_hvg_median=float(np.median(m2["counts_in_hvg"])),
            sha256={p.name: sha256(p) for p in sorted(out.iterdir()) if p.is_file()},
        )
        (out / "input_info.json").write_text(json.dumps(info, indent=2, ensure_ascii=False, default=str))
        print(f"[保存] {out}", flush=True)
    print(f"[完成] 总耗时 {time.time() - t0:.0f} 秒")


if __name__ == "__main__":
    main()
