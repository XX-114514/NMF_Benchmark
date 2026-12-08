"""
s01_preprocess_cansig.py —— 按 CanSig 的方式预处理恶性细胞（直接调用 CanSig 自己的函数）

为什么直接调用而不是重写
------------------------
这一步决定了"和 CanSig 是否可比"。为了避免重写时引入差异，这里 import CanSig 的
`scripts/preprocessing/preprocessing.py`，原样调用其中的 `read_anndata()` 和 `preprocessing()`；
HVG 的计算照抄 `scripts/preprocessing/subsample.py`（n_samples = all 时只做 HVG）。

CanSig 的 preprocessing() 依次做了什么（读源码核实，2026-12-04）
----------------------------------------------------------------
 1. 若 count_type 为 normalized_Exp_data_TPM，先把 log2(TPM+1) 还原为 TPM；
 2. 只保留恶性细胞（obs['cell_type'] 小写等于 'malignant'）；
 3. 删掉表达基因数 < min_genes 的细胞（以及 < min_counts，如设置）；
 4. 删掉线粒体比例 > max_pct_mt 的细胞；
 5. 用 Tirosh 细胞周期基因打分（scanpy.score_genes_cell_cycle），得到 obs['phase']；
 6. 删掉 G1 期细胞数 ≤ 50 的样本 —— 注意：这里只删样本，**不删非 G1 细胞**；
 7. 删掉配置中排除的样本；
 8. layers['counts'] = 计数（UMI 原样；SmartSeq2 的 TPM 四舍五入成"伪计数"）；
    X = 每细胞归一到 1e5 后取 log2(1+x)；
 9. 基因名、细胞名里的 '_' 换成 '-'（为了 R）；
10. 删掉在少于 0.1% 细胞中检测到的基因。
之后的 HVG（subsample.py）：在**全部细胞**（含周期细胞）上，用 X（log2 归一化值）
以 sample 为 batch_key 选 4000 个，scanpy 默认 flavor（seurat）。
只用 G1 细胞是在下游（整合、打分）才做的：CanSig 的 read_adata(remove_cycling=True)。

用法
----
  python -I s01_preprocess_cansig.py <场景名>
场景名见下面的 SCENARIOS。
"""
import sys
import pathlib
import importlib.util

import scanpy as sc

# ---- 参数 ------------------------------------------------------------------
ROOT = pathlib.Path("<NMFBENCH_ROOT>")
CANSIG_REPO = ROOT / "code/CanSig-benchmark"          # CanSig-benchmark main 分支，未修改

N_HVG = 4000             # 来源：CanSig configs/signatures/*.yml 中 n_hvgs: "4000"
HVG_BATCH_KEY = "sample" # 来源：CanSig 配置 batch_key: True → subsample.py 中 batch_key="sample"

# 每个场景的 QC 参数，逐项抄自 CanSig 配置（未写的项使用 CanSig config_parser 的默认值：
# min_genes 默认 1000，max_pct_mt 默认 20，excluded_samples 默认无）
SCENARIOS = {
    # configs/signatures/gbm.yml
    "neftel_smartseq2_brain": dict(raw="Neftel_brain_SmartSeq2.h5ad", min_genes=3000, max_pct_mt=20, excluded=None),
    "neftel_10x_brain":       dict(raw="Neftel_brain_10X.h5ad", min_genes=1000, max_pct_mt=20, excluded=["114"]),
    # configs/signatures/luad.yml（kim_lung 没有写 preprocessing，全部用默认值）
    "kim_lung":               dict(raw="Kim_lung.h5ad", min_genes=1000, max_pct_mt=20, excluded=None),
    # configs/signatures/scc.yml（ji_skin 没有写 preprocessing，全部用默认值）
    "ji_skin":                dict(raw="Ji_skin.h5ad", min_genes=1000, max_pct_mt=20, excluded=None),
    # ---- 第二批（2026-12-04 加入）----
    # configs/signatures/gbm.yml
    "yuan_brain":      dict(raw="Yuan_brain.h5ad", min_genes=700, max_pct_mt=20, excluded=["PJ016", "PJ030"]),
    "couturier_brain": dict(raw="Couturier_brain.h5ad", min_genes=700, max_pct_mt=20,
                            excluded=["BT368-GSC", "BT397_2of2", "BT364_2of2", "BT368-GSC", "BT363_2of2", "BT363-GSC"]),
    "wang_brain":      dict(raw="Wang_brain.h5ad", min_genes=1000, max_pct_mt=5, excluded=None),
    # configs/signatures/luad.yml（没有写 preprocessing，全部用默认值）
    "bischoff_lung":   dict(raw="Bischoff_lung.h5ad", min_genes=1000, max_pct_mt=20, excluded=None),
    "laughney_lung":   dict(raw="Laughney_lung.h5ad", min_genes=1000, max_pct_mt=20, excluded=None),
    # configs/signatures/breast.yml
    "wu_breast":       dict(raw="Wu_breast.h5ad", min_genes=1000, max_pct_mt=20, excluded=["CID3941", "CID4461"]),
}


def load_cansig_preprocessing():
    """以模块方式载入 CanSig 的 preprocessing.py。"""
    path = CANSIG_REPO / "scripts/preprocessing/preprocessing.py"
    spec = importlib.util.spec_from_file_location("cansig_preprocessing", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def main():
    scenario = sys.argv[1]
    cfg = SCENARIOS[scenario]
    in_path = ROOT / "data/raw" / cfg["raw"]
    out_path = ROOT / "data/preprocessed" / f"{scenario}.h5ad"
    if out_path.exists():
        sys.exit(f"[停止] {out_path} 已存在，不覆盖。如需重做请先手动移走。")

    cansig = load_cansig_preprocessing()

    # 1) 读入（CanSig 的 read_anndata 会处理纯数字细胞名、重复名）
    adata = cansig.read_anndata(in_path)
    print(f"[读入] {in_path.name}：{adata.n_obs} 个细胞 × {adata.n_vars} 个基因，"
          f"{adata.obs['sample'].nunique()} 个样本，count_type = {adata.uns['count_type']}")

    # 2) CanSig 预处理（原样调用）
    adata = cansig.preprocessing(
        adata,
        excluded_samples=cfg["excluded"],
        min_genes=cfg["min_genes"],
        min_counts=None,               # CanSig 规则中没有传 min_counts
        max_pct_mt=cfg["max_pct_mt"],
    )
    n_g1 = int((adata.obs["phase"] == "G1").sum())
    print(f"[预处理后] {adata.n_obs} 个恶性细胞（其中 G1 期 {n_g1} 个）× {adata.n_vars} 个基因，"
          f"{adata.obs['sample'].nunique()} 个样本")

    # 3) HVG（照抄 subsample.py；在全部细胞上算，X 是 log2 归一化值）
    hvg = sc.pp.highly_variable_genes(adata, n_top_genes=N_HVG, batch_key=HVG_BATCH_KEY, inplace=False)
    col = f"highly_variable_{N_HVG}_True"
    adata.var[col] = hvg["highly_variable"].values
    print(f"[HVG] {col}：{int(adata.var[col].sum())} 个基因")

    # 4) 保存（与 CanSig 的 write_anndata 相同：字符串转类别后写出）
    out_path.parent.mkdir(parents=True, exist_ok=True)
    adata.strings_to_categoricals()
    adata.write_h5ad(out_path)
    print(f"[保存] {out_path}")


if __name__ == "__main__":
    main()
