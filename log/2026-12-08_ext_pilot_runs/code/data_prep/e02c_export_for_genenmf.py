"""
e02c_export_for_genenmf.py —— 为 GeneNMF 导出 CanSig 口径的输入

GeneNMF 在 CanSig 中的输入和其他方法不同（读源码核实）：
  - 细胞：预处理后的**全部**恶性细胞（不只 G1 期）——CanSig 的 GeneNMF 直接读 subsample 输出转成的 rds；
  - 基因：全部基因；GeneNMF 在每个样本内自己选 8000 个 HVG（multiNMF 的 nfeatures = 8000）；
  - 表达值：Seurat 的 counts 槽 = layers['counts']，data 槽 = X（每细胞归一到 1e5 后 log2(1+x)）。
这里把这两个矩阵和细胞信息导出成 Matrix Market，供 run_genenmf.R 构建每个样本的 Seurat 对象。

输出：data/inputs_genenmf/<场景>/ 下 counts.mtx、logdata.mtx（都是 基因 × 细胞）、genes.txt、cells.txt、cell_meta.tsv
用法：python -I e02c_export_for_genenmf.py <场景>
"""
import sys
import pathlib

import scipy.io
import scipy.sparse as sp
import anndata as ad

ROOT = pathlib.Path("<NMFBENCH_ROOT>/ext_pilot")


def main():
    scenario = sys.argv[1]
    out = ROOT / "data/inputs_genenmf" / scenario
    if out.exists():
        sys.exit(f"[停止] {out} 已存在，不覆盖")
    out.mkdir(parents=True)
    adata = ad.read_h5ad(ROOT / "data/preprocessed" / f"{scenario}.h5ad")
    print(f"[读入] {scenario}：{adata.n_obs} 个细胞（全部周期）× {adata.n_vars} 个基因")
    scipy.io.mmwrite(str(out / "counts.mtx"), sp.csr_matrix(adata.layers["counts"]).T.tocoo())
    scipy.io.mmwrite(str(out / "logdata.mtx"), sp.csr_matrix(adata.X).T.tocoo())
    (out / "genes.txt").write_text("\n".join(adata.var_names) + "\n")
    (out / "cells.txt").write_text("\n".join(adata.obs_names) + "\n")
    adata.obs[["sample", "phase"]].to_csv(out / "cell_meta.tsv", sep="\t")
    print(f"[保存] {out}")


if __name__ == "__main__":
    main()
