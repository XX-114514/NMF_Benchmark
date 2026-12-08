"""
s02b_make_toy_input.py —— 从一个真实场景里切出一个很小的玩具输入，用来几秒内试跑每个方法

做法：取前 4 个样本、每个样本前 50 个细胞（共 200 个），再取这些细胞中平均计数最高的 500 个基因。
输出到 data/inputs/toy_<场景>/，文件格式与 s02 完全相同，所以方法脚本不用改。
这只用来检查代码能否运行、输出形状和方向是否正确，不用于任何结论。

用法：python -I s02b_make_toy_input.py <场景>
"""
import sys
import shutil
import pathlib

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse as sp

ROOT = pathlib.Path("<NMFBENCH_ROOT>")
N_SAMPLES, CELLS_PER_SAMPLE, N_GENES = 4, 50, 500


def main():
    scenario = sys.argv[1]
    src, dst = ROOT / "data/inputs" / scenario, ROOT / "data/inputs" / f"toy_{scenario}"
    if dst.exists():
        shutil.rmtree(dst)            # 玩具数据可以重建
    dst.mkdir(parents=True)

    counts = sp.csr_matrix(scipy.io.mmread(str(src / "counts_genes_x_cells.mtx")))
    genes = (src / "genes.txt").read_text().split()
    meta = pd.read_csv(src / "cell_meta.tsv", sep="\t", index_col=0)

    keep_samples = meta["sample"].unique()[:N_SAMPLES]
    cell_idx = np.concatenate([np.where(meta["sample"].to_numpy() == s)[0][:CELLS_PER_SAMPLE] for s in keep_samples])
    sub = counts[:, cell_idx]
    gene_idx = np.argsort(-np.asarray(sub.mean(axis=1)).ravel())[:N_GENES]
    gene_idx.sort()
    sub = sub[gene_idx, :]

    scipy.io.mmwrite(str(dst / "counts_genes_x_cells.mtx"), sub.tocoo(), field="integer")
    (dst / "genes.txt").write_text("\n".join(np.array(genes)[gene_idx]) + "\n")
    (dst / "cells.txt").write_text("\n".join(meta.index[cell_idx]) + "\n")
    meta.iloc[cell_idx].to_csv(dst / "cell_meta.tsv", sep="\t")
    print(f"[玩具] {dst}：{sub.shape[0]} 个基因 × {sub.shape[1]} 个细胞，{len(keep_samples)} 个样本")


if __name__ == "__main__":
    main()
