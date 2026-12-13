"""
s02_make_inputs.py —— 为所有 NMF 方法准备同一份输入矩阵

所有方法共用的输入（这是"公平比较"的前提）
------------------------------------------
- 细胞：只用 G1 期恶性细胞。
    来源：CanSig 的早整合方法都经过 read_adata(remove_cycling=True)，打分（corrs.py）也只用 G1 细胞。
    注意：CanSig 的 GeneNMF 用的是全部细胞、每个样本自选 8000 个基因，口径和这里不同。
- 基因：CanSig 预处理里选出的 4000 个 HVG（列 highly_variable_4000_True）。
    cNMF 等方法默认会自己选 HVG，这里统一用这份列表，不让它们自选。
- 计数：layers['counts']。10x 是 UMI 原样；SmartSeq2 是 TPM 四舍五入后的"伪计数"。
- 文库大小：在 4000 个 HVG 之外的**全部基因**上求和（与 T/NK 预实验一致：
  CP10k 的分母用选基因之前的总计数），供各方法自行计算 CP10k。

输出目录 data/inputs/<场景>/
  counts_genes_x_cells.mtx   基因 × 细胞 的计数（Matrix Market；R 与 Python 都能直接读）
  genes.txt / cells.txt      行名、列名，与 mtx 的行、列一一对应
  cell_meta.tsv              每个细胞：sample、phase、library_size_allgenes
  input_info.json            形状、计数类型、是否为整数、各文件的 sha256

用法：python -I e02_make_inputs.py <场景名> <g1|all> [drop_zero_genes]
  drop_zero_genes（2026-12-13 加，用户选方案 A）：去掉在所选细胞里计数全为 0 的 HVG，去掉的基因写进 input_info.json。
    起因：tirosh_oligodendroglioma 的 HVG 是在全部周期的细胞上选的，SPC24 只在 35 个 S/G2M 细胞里表达，
    只取 G1 细胞后整行为 0，R 的 NMF 包（brunet、nsNMF、log1pNMF）拒绝全零行，77 个任务失败。
  g1  = 只用 G1 期细胞（文献签名类，与 cansig_pilot 相同）
  all = 用全部细胞（扰动类：真值是处理条件，不是在 G1 细胞上打分的签名）
本文件由 cansig_pilot/data_prep/s02_make_inputs.py 复制，改动：路径、细胞规则参数、cell_meta 里多带出条件列。
"""
import sys
import json
import hashlib
import pathlib

import numpy as np
import scipy.io
import scipy.sparse as sp
import anndata as ad

ROOT = pathlib.Path("<NMFBENCH_ROOT>/ext_pilot")
HVG_COLUMN = "highly_variable_4000_True"   # 来源：s01 中按 CanSig 计算的 HVG


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def main():
    scenario, cells_rule = sys.argv[1], sys.argv[2]
    assert cells_rule in ("g1", "all")
    drop_zero = len(sys.argv) > 3 and sys.argv[3] == "drop_zero_genes"
    assert len(sys.argv) <= 3 or drop_zero, "第三个参数只能是 drop_zero_genes"
    in_path = ROOT / "data/preprocessed" / f"{scenario}.h5ad"
    out_dir = ROOT / "data/inputs" / scenario
    if out_dir.exists():
        sys.exit(f"[停止] {out_dir} 已存在，不覆盖。")
    out_dir.mkdir(parents=True)

    adata = ad.read_h5ad(in_path)
    print(f"[读入] {in_path.name}：{adata.n_obs} 个细胞 × {adata.n_vars} 个基因")

    # 1) 文库大小：在全部基因上求和（先算，再选基因）
    counts_all = adata.layers["counts"]
    library_size = np.asarray(counts_all.sum(axis=1)).ravel()

    # 2) 只保留 G1 期细胞
    is_g1 = (adata.obs["phase"] == "G1").to_numpy() if cells_rule == "g1" else np.ones(adata.n_obs, dtype=bool)
    print(f"[细胞] 规则 {cells_rule}：保留 {is_g1.sum()} / 全部 {adata.n_obs}")

    # 3) 只保留 4000 个 HVG
    is_hvg = adata.var[HVG_COLUMN].to_numpy()
    print(f"[基因] HVG {is_hvg.sum()} / 全部 {adata.n_vars}")

    dropped = []
    if drop_zero:
        g1_sum = np.asarray(adata[is_g1, :].layers["counts"].sum(axis=0)).ravel()
        zero_in_cells = is_hvg & (g1_sum == 0)
        dropped = list(adata.var_names[zero_in_cells])
        is_hvg = is_hvg & ~zero_in_cells
        print(f"[基因] 去掉所选细胞里全为 0 的 HVG {len(dropped)} 个：{dropped}")

    sub = adata[is_g1, is_hvg]
    counts = sp.csr_matrix(sub.layers["counts"])          # 细胞 × 基因

    # 4) 检查：每个细胞、每个基因在 HVG 内至少有一个非零计数（否则 NMF 会出问题）
    zero_cells = int((np.asarray(counts.sum(axis=1)).ravel() == 0).sum())
    zero_genes = int((np.asarray(counts.sum(axis=0)).ravel() == 0).sum())
    print(f"[检查] HVG 内全零的细胞 {zero_cells} 个，全零的基因 {zero_genes} 个（预期都为 0）")
    is_integer = bool(np.all(np.mod(counts.data, 1) == 0))
    print(f"[检查] 计数是否全为整数：{is_integer}")

    # 5) 写出（转置成 基因 × 细胞，这是 NMF 文献里 X = W H 的常用方向）
    mtx_path = out_dir / "counts_genes_x_cells.mtx"
    scipy.io.mmwrite(str(mtx_path), counts.T.tocoo(), field="integer" if is_integer else "real")
    (out_dir / "genes.txt").write_text("\n".join(sub.var_names) + "\n")
    (out_dir / "cells.txt").write_text("\n".join(sub.obs_names) + "\n")
    extra = [c for c in sub.obs.columns if c.startswith("cond_")]          # 扰动类的条件标签（真值），方法脚本不读
    meta = sub.obs[["sample", "phase"] + extra].copy()
    meta["library_size_allgenes"] = library_size[is_g1]
    meta.to_csv(out_dir / "cell_meta.tsv", sep="\t")

    info = dict(
        scenario=scenario,
        source_h5ad=str(in_path),
        n_genes=int(sub.n_vars), n_cells=int(sub.n_obs), n_samples=int(sub.obs["sample"].nunique()),
        count_type=str(adata.uns.get("count_type", "unknown (removed by CanSig preprocessing)")),
        counts_are_integer=is_integer,
        cells_rule="phase == G1 (CanSig read_adata remove_cycling=True)" if cells_rule == "g1" else "all cells passing QC (perturbation scenario)",
        genes_rule=HVG_COLUMN + ("，再去掉所选细胞里计数全为 0 的基因" if drop_zero else ""),
        dropped_zero_genes=dropped,
        library_size_rule="sum of counts over ALL genes before HVG selection",
        sha256={p.name: sha256(p) for p in sorted(out_dir.iterdir()) if p.is_file()},
    )
    (out_dir / "input_info.json").write_text(json.dumps(info, indent=2, ensure_ascii=False))
    print(f"[保存] {out_dir}：{info['n_genes']} 个基因 × {info['n_cells']} 个细胞，{info['n_samples']} 个样本")


if __name__ == "__main__":
    main()
