"""s02_make_toy.py —— 从 tnk_atlas 随机抽 3000 个细胞做玩具场景 toy_tnk，只用来检查各方法脚本能否走通。
用法：python -I s02_make_toy.py"""
import shutil, pathlib, numpy as np, pandas as pd, scipy.sparse as sp, h5py
ROOT = pathlib.Path("<NMFBENCH_ROOT>/tb_atlas/data/inputs")
src, out = ROOT / "tnk_atlas", ROOT / "toy_tnk"
out.mkdir(exist_ok=False)
with h5py.File(src / "counts_cells_x_genes.h5") as f:
    X = sp.csr_matrix((f["data"][:], f["indices"][:], f["indptr"][:]), shape=tuple(f["shape"][:]))
meta = pd.read_csv(src / "cell_meta.tsv", sep="\t", index_col=0)
# 取细胞最多的 5 个来源各 600 个细胞，这样 LIGER 的"按来源分组"也能测到
top = meta["source"].value_counts().index[:5]
rng = np.random.default_rng(1)
idx = np.sort(np.concatenate([rng.choice(np.flatnonzero(meta["source"].to_numpy() == s), 600, replace=False) for s in top]))
Xs = X[idx]; keep = np.flatnonzero(np.asarray(Xs.sum(0)).ravel() > 0); Xs = Xs[:, keep].tocsr(); Xs.sort_indices()
with h5py.File(out / "counts_cells_x_genes.h5", "w") as f:
    f["data"] = Xs.data.astype(np.int32); f["indices"] = Xs.indices.astype(np.int32); f["indptr"] = Xs.indptr.astype(np.int64)
    f["shape"] = np.array(Xs.shape, dtype=np.int64)
genes = np.array((src / "genes.txt").read_text().split())[keep]
(out / "genes.txt").write_text("\n".join(genes) + "\n"); (out / "cells.txt").write_text("\n".join(meta.index[idx]) + "\n")
meta.iloc[idx].to_csv(out / "cell_meta.tsv", sep="\t", index_label="cell")
print(Xs.shape, Xs.nnz)
