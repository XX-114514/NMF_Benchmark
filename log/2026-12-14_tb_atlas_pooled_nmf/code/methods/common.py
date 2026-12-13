"""
common.py —— Python 方法脚本共用的几个小函数（每个函数都很短，方便人工核对）

约定
----
- 输入矩阵 X：基因 × 细胞（与 NMF 文献的 X ≈ W H 一致）。
- 输出 W：基因 × K（程序的基因载荷）；H：K × 细胞（每个细胞对每个程序的使用度）。
- W、H 都按方法的原始输出保存，不做任何缩放；尺度如何处理写在 run_info.json 里。
"""
import json
import time
import pathlib

import numpy as np
import pandas as pd
import h5py
import scipy.sparse as sp

ROOT = pathlib.Path("<NMFBENCH_ROOT>/tb_atlas")


def load_input(scenario):
    """读入 s02 生成的统一输入。

    返回 counts（基因 × 细胞，CSR 稀疏矩阵）、genes、cells、cell_meta（DataFrame，索引为细胞名）。
    例：counts.shape == (4000, 711683)，len(genes) == 4000，len(cells) == 711683
    tb_atlas 版：输入存成 HDF5 里的 CSR（细胞 × 基因），这里读出后转成 基因 × 细胞（与 CanSig 版的约定相同）。
    """
    d = ROOT / "data/inputs" / scenario
    with h5py.File(d / "counts_cells_x_genes.h5", "r") as f:
        cxg = sp.csr_matrix((f["data"][:].astype(np.float64), f["indices"][:], f["indptr"][:]), shape=tuple(f["shape"][:]))
    counts = cxg.T.tocsr()     # 基因 × 细胞
    counts.eliminate_zeros()   # 去掉显式存储的 0：sklearn 的 KL 损失要求稀疏矩阵里只存非零值
    genes = (d / "genes.txt").read_text().split()
    cells = (d / "cells.txt").read_text().split()
    meta = pd.read_csv(d / "cell_meta.tsv", sep="\t", index_col=0)
    assert counts.shape == (len(genes), len(cells)), "mtx 形状与基因、细胞名单不一致"
    assert list(meta.index) == cells, "cell_meta 的细胞顺序与 cells.txt 不一致"
    return counts, genes, cells, meta


def to_cp10k(counts, library_size):
    """CP10k：每个细胞的计数除以该细胞的文库大小，再乘 1e4。

    library_size 用 s02 中在**全部基因**上求和的值（不是 4000 个 HVG 之和）。
    例：某细胞文库大小 20000，某基因计数 4 → 4 / 20000 * 1e4 = 2.0
    """
    scale = 1e4 / np.asarray(library_size, dtype=float)       # 每个细胞一个系数
    X = sp.csr_matrix(counts.multiply(scale[np.newaxis, :]))      # 按列（细胞）缩放
    X.eliminate_zeros()
    return X


def scale_genes_unit_variance(X):
    """每个基因（行）除以它在细胞间的标准差，不减均值（保持非负）。

    这等价于在 Frobenius 损失里给每个基因加权 1/σ_g²：缩放前低方差基因对损失的贡献很小，
    缩放后各基因的贡献相近。cNMF 和 LIGER 都用这种"缩放但不中心化"的做法。
    例：某基因在细胞间的标准差为 0.5，则它的所有值乘以 2。
    """
    X = sp.csr_matrix(X, dtype=float)
    mean = np.asarray(X.mean(axis=1)).ravel()
    mean_sq = np.asarray(X.multiply(X).mean(axis=1)).ravel()
    sd = np.sqrt(np.maximum(mean_sq - mean ** 2, 0.0))
    sd[sd == 0] = 1.0                                           # 防止除以 0（s02 已保证没有全零基因）
    X = sp.csr_matrix(X.multiply((1.0 / sd)[:, np.newaxis]))
    X.eliminate_zeros()
    return X, sd


def save_result(run_dir, W, H, genes, cells, info):
    """保存 W（基因 × K）、H（K × 细胞）和运行信息，并做最基本的检查。"""
    run_dir = pathlib.Path(run_dir)
    run_dir.mkdir(parents=True, exist_ok=True)
    K = W.shape[1]
    assert W.shape == (len(genes), K), f"W 形状 {W.shape} 不是 基因 × K"
    assert H.shape == (K, len(cells)), f"H 形状 {H.shape} 不是 K × 细胞"
    names = [f"P{k + 1}" for k in range(K)]
    pd.DataFrame(W, index=genes, columns=names).to_csv(run_dir / "W.tsv.gz", sep="\t")
    # tb_atlas 版：细胞有几十万个，H 改存成"细胞 × K"的长表（每行一个细胞），float32 精度（%.6g）
    save_cells_by_k(run_dir / "H_cells_x_K.tsv.gz", H.T, cells, names)
    import os, socket
    info = dict(info, peak_rss_mb=peak_rss_mb(), host=socket.gethostname(), slurm_job=os.environ.get("SLURM_JOB_ID"),
                slurm_array_job=os.environ.get("SLURM_ARRAY_JOB_ID"), slurm_array_task=os.environ.get("SLURM_ARRAY_TASK_ID"),
                threads=os.environ.get("OMP_NUM_THREADS"), cpus_allocated=os.environ.get("SLURM_CPUS_PER_TASK"),
                n_genes=len(genes), n_cells=len(cells), finished=time.strftime("%Y-%m-%dT%H:%M:%S%z"))
    (run_dir / "run_info.json").write_text(json.dumps(info, indent=2, ensure_ascii=False, default=str))
    print(f"[保存] {run_dir}：W {W.shape}，H {H.shape}")


def save_cells_by_k(path, M, cells, names):
    """把 细胞 × K 的矩阵写成 tsv.gz（第一列 cell，其余每列一个程序）。"""
    df = pd.DataFrame(np.asarray(M, dtype=np.float32), columns=names)
    df.insert(0, "cell", cells)
    df.to_csv(path, sep="\t", index=False, float_format="%.6g", compression={"method": "gzip", "compresslevel": 4})


def peak_rss_mb():
    """本进程（含已结束的子进程）的峰值内存，MB。"""
    import resource
    return round(max(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss, resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss) / 1024, 1)


class Timer:
    """记录墙钟时间：with Timer() as t: ...；之后 t.seconds 为耗时（秒）。"""
    def __enter__(self):
        self.start = time.time()
        return self

    def __exit__(self, *args):
        self.seconds = round(time.time() - self.start, 2)
