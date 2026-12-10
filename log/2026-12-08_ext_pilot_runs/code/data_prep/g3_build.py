"""
g3_build.py —— 扰动类数据集的预处理：读入 → 选细胞 → QC → 分层抽样 → 归一化、周期打分、选 HVG → 保存 h5ad

和文献签名类（e01）的关系
------------------------
QC、周期打分、归一化、基因过滤都直接调用 CanSig preprocessing.py 里的同名函数，HVG 的选法也相同；
不同的只有三处，因为扰动数据没有"恶性细胞""患者""G1 期签名"这些概念：
  1. 细胞：不筛恶性细胞，改为按每个场景的规则选出有明确处理标签的细胞；
  2. QC 阈值：min_genes = 200（CanSig 默认 1000 会删掉大部分 sci-Plex 细胞，其中位基因数约 950–2300）；max_pct_mt = 20 不变；
  3. 规模：按处理条件分层抽样到最多 10000 个细胞（第一批 CanSig 数据集是 2 千到 1.5 万个细胞，
     R 包 NMF 的 nsNMF 在 1.5 万细胞上已要 28 小时）。抽样规则：给每个条件一个相同的上限 c，
     取使总数不超过 10000 的最大 c；小于 c 的条件全取。随机种子固定为 0。
另外，后面生成输入时用全部细胞周期的细胞（e02 的 all 规则），不只取 G1 期。
以上 3 处的数值（200、10000、种子 0）是 Claude 定的，未经用户确认。

每个场景的"样本"（多样本方法 LIGER、GeneNMF 以及 HVG 的 batch_key 要用）
  有天然的、与处理无关的分组时才设：Norman 的 8 个上样通道、MIX-Seq 和 Jiang 的细胞系。
  其余场景只有一个样本（写成 s1），不运行 LIGER 和 GeneNMF。

obs 里以 cond_ 开头的列是处理条件（真值），会带到 cell_meta.tsv，方法脚本不读它们。

用法：python -I g3_build.py <场景名>
"""
import sys, io, tarfile, pathlib, importlib.util
import numpy as np, pandas as pd, scipy.sparse as sp, scipy.io
import anndata as ad, scanpy as sc

BASE = pathlib.Path("<NMFBENCH_ROOT>")
ROOT = BASE / "ext_pilot"
SRC = BASE / "data/external/perturb_g3"
MIN_GENES, MAX_PCT_MT, MAX_CELLS, SEED, N_HVG = 200, 20, 10000, 0, 4000


def cansig():
    spec = importlib.util.spec_from_file_location("cansig_preprocessing", BASE / "code/CanSig-benchmark/scripts/preprocessing/preprocessing.py")
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m


def from_h5ad(name, keep):
    """读 scPerturb 的 h5ad，keep(obs) 返回要保留的细胞（布尔数组）。只把保留的细胞读进内存。"""
    b = ad.read_h5ad(SRC / "scperturb" / name, backed="r")
    idx = np.flatnonzero(np.asarray(keep(b.obs)))
    a = b[idx].to_memory(); a.X = sp.csr_matrix(a.X, dtype=np.float32)
    return ad.AnnData(a.X, obs=a.obs.copy(), var=pd.DataFrame(index=a.var_names))


# ---------------- 各场景的读入规则：返回 AnnData（X = 原始计数），obs 含 sample、cond_*、stratum ----------------
def sciplex2():
    a = from_h5ad("SrivatsanTrapnell2020_sciplex2.h5ad", lambda o: o["perturbation"].astype(str).isin(["Dex", "Nutlin", "SAHA", "BMS"]))
    o = a.obs
    a.obs = pd.DataFrame({"sample": "s1", "cond_drug": o["perturbation"].astype(str), "cond_dose": o["dose_value"].astype(float)}, index=o.index)
    a.obs["stratum"] = a.obs["cond_drug"] + "|" + a.obs["cond_dose"].astype(str)
    return a


def sciplex4(line):
    a = from_h5ad("SrivatsanTrapnell2020_sciplex4.h5ad", lambda o: o["cell_line"].astype(str) == line)
    o = a.obs
    a.obs = pd.DataFrame({"sample": "s1", "cond_agent1": o["perturbation"].astype(str), "cond_dose1": o["dose_value"].astype(float),
                          "cond_agent2": o["perturbation_2"].astype(str), "cond_dose2": o["dose_value_2"].astype(float)}, index=o.index)
    a.obs["stratum"] = a.obs[["cond_agent1", "cond_dose1", "cond_agent2", "cond_dose2"]].astype(str).agg("|".join, axis=1)
    return a


def adamson():
    main = ["3x_neg_ctrl_pMJ144-1", "3x_neg_ctrl_pMJ144-2", "PERK_only_pMJ146", "IRE1_only_pMJ148", "ATF6_only_pMJ145",
            "ATF6_PERK_pMJ150", "ATF6_IRE1_pMJ152", "PERK_IRE1_pMJ154", "ATF6_PERK_IRE1_pMJ158"]
    a = from_h5ad("AdamsonWeissman2016_GSM2406677_10X005.h5ad", lambda o: o["perturbation"].astype(str).isin(main))
    g = a.obs["perturbation"].astype(str)
    a.obs = pd.DataFrame({"sample": "s1", "cond_guide": g, "cond_PERK": g.str.contains("PERK").astype(int),
                          "cond_IRE1": g.str.contains("IRE1").astype(int), "cond_ATF6": g.str.contains("ATF6").astype(int)}, index=a.obs.index)
    a.obs["stratum"] = a.obs["cond_guide"].str.replace(r"_pMJ.*", "", regex=True)      # 两个对照向导合成一层
    return a


def norman():
    a = from_h5ad("NormanWeissman2019_filtered.h5ad", lambda o: o["perturbation"].astype(str) != "nan")
    o = a.obs
    a.obs = pd.DataFrame({"sample": "gem" + o["gemgroup"].astype(str), "cond_perturbation": o["perturbation"].astype(str),
                          "cond_nperts": o["nperts"].astype(int)}, index=o.index)
    a.obs["stratum"] = a.obs["cond_perturbation"]
    return a


def mixseq_pool24():
    """24 个细胞系的那个混合池：DMSO、idasanutlin、trametinib、bortezomib，各 6 和 24 小时（文件里 channel 为空的那批）。"""
    def keep(o):
        ok = (o["cell_quality"].astype(str) == "normal") & (o["channel"].astype(str) == "nan") & o["time"].astype(str).isin(["6", "24"])
        lines = set(o.loc[ok & (o["perturbation"].astype(str) == "Idasanutlin"), "cell_line"].astype(str))
        return ok & o["cell_line"].astype(str).isin(lines) & o["perturbation"].astype(str).isin(["control", "Idasanutlin", "Trametinib", "Bortezomib"])
    a = from_h5ad("McFarlandTsherniak2020.h5ad", keep)
    o = a.obs
    a.obs = pd.DataFrame({"sample": o["cell_line"].astype(str), "cond_drug": o["perturbation"].astype(str), "cond_time_h": o["time"].astype(int),
                          "cond_depmap_id": o["DepMap_ID"].astype(str)}, index=o.index)
    a.obs["stratum"] = a.obs[["sample", "cond_drug", "cond_time_h"]].astype(str).agg("|".join, axis=1)
    return a


def cook(line):
    """Cook 2020：一个细胞系的 3 个时间序列（TGFB1、EGF、TNF）合在一起；基因取三个矩阵的交集。"""
    parts = []
    with tarfile.open(SRC / "cook2020_emt_GSE147405/GSE147405_suppl.tar") as tf:
        mem = {pathlib.Path(m.name).name: m for m in tf}
        for tr in ("TGFB1", "EGF", "TNF"):
            cnt = pd.read_csv(io.BytesIO(tf.extractfile(mem[f"GSE147405_{line}_{tr}_TimeCourse_UMI_matrix.csv.gz"]).read()), compression="gzip", index_col=0)
            md = pd.read_csv(io.BytesIO(tf.extractfile(mem[f"GSE147405_{line}_{tr}_TimeCourse_metadata.csv.gz"]).read()), compression="gzip", index_col=0)
            assert list(cnt.columns) == list(md.index)
            x = ad.AnnData(sp.csr_matrix(cnt.T.values, dtype=np.float32), obs=pd.DataFrame(
                {"sample": "s1", "cond_treatment": tr, "cond_time": md["Time"].astype(str).values, "cond_mix": md["Mix"].astype(str).values,
                 "doublet": md["Doublet"].astype(str).values}, index=[f"{tr}-{c}" for c in cnt.columns]), var=pd.DataFrame(index=cnt.index.astype(str)))
            parts.append(x[x.obs["doublet"] == "Singlet"].copy())
    a = ad.concat(parts, join="inner"); del a.obs["doublet"]
    a.obs["stratum"] = a.obs["cond_treatment"] + "|" + a.obs["cond_time"]
    return a


def jiang(p):
    """Jiang 2025：读 g3_jiang_export.R 导出的抽样结果（抽样已在 R 里按 细胞系 × 靶基因 分层做完）。"""
    d = ROOT / "data/raw" / f"jiang_{p}"
    X = sp.csr_matrix(scipy.io.mmread(str(d / "counts_genes_x_cells.mtx")).T, dtype=np.float32)
    md = pd.read_csv(d / "cell_meta.tsv", sep="\t", index_col=0)
    a = ad.AnnData(X, obs=pd.DataFrame({"sample": md["cell_type"].astype(str), "cond_target_gene": md["gene"].astype(str), "cond_guide": md["guide"].astype(str),
                                        "cond_mixscale_score": md["mixscale_score"].astype(float), "cond_batch": md["Batch_info"].astype(str)}, index=md.index),
                   var=pd.DataFrame(index=(d / "genes.txt").read_text().split("\n")[:X.shape[1]]))
    a.obs["stratum"] = a.obs["sample"] + "|" + a.obs["cond_target_gene"]
    return a


IFN_PATHWAY = ["IFNGR1", "IFNGR2", "JAK1", "JAK2", "STAT1"]   # Frangieh 原文所说的 IFNγ-JAK/STAT 模块


def frangieh_ifng():
    """Frangieh 2021（Perturb-CITE-seq）：患者来源的黑色素瘤细胞系 2686，只取"对照"和"IFNγ（1 ng/ml，16 小时）"两种条件，不取共培养。
    只用恰好检出 1 条向导的细胞（MOI = 1）：scPerturb 的 perturbation 列对多向导细胞的标注不可靠
    （例：guide_id = "STAT1_3;NO_SITE_411" 被标成 control），所以靶基因一律从 guide_id 自己解析。
    分层：条件 ×（5 个 IFNγ 通路基因各一层，其余合成一层）。通路敲除的细胞全取，其余两层取相同上限。
    这样 IFNγ 条件里约两成细胞是"加了 IFNγ 但通路被敲除"，可以把"受了刺激"和"程序开着"分开。
    以上规则（MOI = 1、不取共培养、分层方式）是 Claude 定的，未经用户逐项确认。"""
    a = from_h5ad("FrangiehIzar2021_RNA.h5ad", lambda o: o["perturbation_2"].astype(str).isin(["Control", "IFNγ"]) & (o["MOI"].astype(int) == 1))
    o = a.obs
    guide = o["guide_id"].astype(str)
    assert not guide.str.contains(";").any() and not (guide == "nan").any()
    is_ctrl = guide.str.startswith("NO_SITE") | guide.str.startswith("ONE_NON-GENE_SITE")
    gene = guide.str.replace(r"_\d+$", "", regex=True).where(~is_ctrl, "NT")
    cond = o["perturbation_2"].astype(str).map({"Control": "control", "IFNγ": "IFNG"})
    cls = np.where(is_ctrl, "ctrl_guide", np.where(gene.isin(IFN_PATHWAY), "ifn_pathway_ko", "other_ko"))
    a.obs = pd.DataFrame({"sample": "s1", "cond_condition": cond.values, "cond_target_gene": gene.values, "cond_guide": guide.values,
                          "cond_class": cls}, index=o.index)
    a.obs["stratum"] = a.obs["cond_condition"] + "|" + np.where(a.obs["cond_class"] == "ifn_pathway_ko", a.obs["cond_target_gene"], "rest")
    return a


SCENARIOS = {
    "frangieh_ifng": frangieh_ifng,
    "sciplex2_a549": sciplex2,
    "sciplex4_a549": lambda: sciplex4("A549"), "sciplex4_mcf7": lambda: sciplex4("MCF7"),
    "adamson_upr": adamson, "norman2019": norman, "mixseq_pool24": mixseq_pool24,
    "cook_a549": lambda: cook("A549"), "cook_du145": lambda: cook("DU145"), "cook_mcf7": lambda: cook("MCF7"), "cook_ovca420": lambda: cook("OVCA420"),
    "jiang_tgfb": lambda: jiang("TGFB"), "jiang_ifng": lambda: jiang("IFNG"), "jiang_ifnb": lambda: jiang("IFNB"),
    "jiang_tnfa": lambda: jiang("TNFA"), "jiang_ins": lambda: jiang("INS"),
}


def stratified_sample(strata, max_cells, seed):
    """每层上限 c 相同，取使总数 ≤ max_cells 的最大 c。例：层大小 [5, 100, 100]、max_cells = 65 → c = 30 → 取 [5, 30, 30]。"""
    n = strata.value_counts()
    if n.sum() <= max_cells: return np.ones(len(strata), dtype=bool), None
    c = max(c for c in range(1, int(n.max()) + 1) if np.minimum(n, c).sum() <= max_cells) if np.minimum(n, 1).sum() <= max_cells else 1
    rng = np.random.default_rng(seed); keep = np.zeros(len(strata), dtype=bool); pos = np.arange(len(strata))
    for s, idx in pd.Series(pos).groupby(strata.values, sort=True):
        keep[rng.choice(idx.values, size=min(len(idx), c), replace=False)] = True
    return keep, c


def main():
    scenario = sys.argv[1]
    out = ROOT / "data/preprocessed" / f"{scenario}.h5ad"
    if out.exists(): sys.exit(f"[停止] {out} 已存在，不覆盖。")
    cs = cansig()
    a = SCENARIOS[scenario]()
    a.var_names_make_unique(); a.obs_names_make_unique()
    assert np.all(a.X.data == np.round(a.X.data)), "计数不是整数"
    print(f"[读入] {scenario}：{a.n_obs} 个细胞 × {a.n_vars} 个基因，{a.obs['sample'].nunique()} 个样本，{a.obs['stratum'].nunique()} 个条件层")
    # QC（CanSig 的函数）
    a = cs.remove_low_count_cells(a, min_counts=None, min_genes=MIN_GENES)
    a = cs.remove_high_mt_cells(a, MAX_PCT_MT)
    print(f"[QC 后] {a.n_obs} 个细胞；线粒体基因 {int(a.var['mt'].sum())} 个，线粒体比例中位数 {a.obs['pct_counts_mt'].median():.2f}%")
    # 分层抽样
    keep, cap = stratified_sample(a.obs["stratum"], MAX_CELLS, SEED)
    a = a[keep].copy()
    print(f"[抽样] 每层上限 {cap} → {a.n_obs} 个细胞；每层细胞数：最少 {a.obs['stratum'].value_counts().min()}，中位 {int(a.obs['stratum'].value_counts().median())}")
    # 周期打分 → 归一化（与 CanSig 的顺序相同：先在原始计数上打分，再归一化）
    a = cs.score_cell_cycle(a)
    a.uns["count_type"] = "Exp_data_UMIcounts"
    a = cs.set_tpm_counts(a, "10x")                    # layers['counts'] = 计数；X = 归一到 1e5 后 log2(1+x)
    a = cs.r_names(a)
    sc.pp.filter_genes(a, min_cells=int(0.001 * a.n_obs))
    # HVG：与 e01 相同（seurat flavor，4000 个）；只有一个样本时不设 batch_key
    multi = a.obs["sample"].nunique() > 1
    hvg = sc.pp.highly_variable_genes(a, n_top_genes=N_HVG, batch_key="sample" if multi else None, inplace=False)
    a.var[f"highly_variable_{N_HVG}_True"] = hvg["highly_variable"].values
    print(f"[预处理后] {a.n_obs} 个细胞 × {a.n_vars} 个基因；HVG {int(hvg['highly_variable'].sum())} 个（batch_key = {'sample' if multi else '无'}）；"
          f"周期：{a.obs['phase'].value_counts().to_dict()}")
    print("[条件层] " + "; ".join(f"{k}={v}" for k, v in a.obs["stratum"].value_counts().sort_index().head(40).items()))
    a.uns["g3_rules"] = dict(min_genes=MIN_GENES, max_pct_mt=MAX_PCT_MT, max_cells=MAX_CELLS, seed=SEED, cap_per_stratum=-1 if cap is None else int(cap))
    a.strings_to_categoricals(); a.write_h5ad(out)
    print(f"[保存] {out}")


if __name__ == "__main__":
    main()
