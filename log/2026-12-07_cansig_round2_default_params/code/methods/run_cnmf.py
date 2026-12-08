"""
run_cnmf.py —— cNMF（consensus NMF，Kotliar et al. 2019）

cNMF 在做什么（原理轴上的位置）
------------------------------
1. 输入原始计数；先按每个细胞归一，再把每个基因缩放到单位方差（不中心化）
   → 相当于 Frobenius 损失 + 按 1/σ² 给基因加权（与 sklearn_fro_varnorm 的输入处理相同）；
2. 用不同随机种子重复做 n_iter 次 NMF（默认 Frobenius 损失）；
3. 把所有重复得到的程序放在一起，删掉"离群"的程序（局部密度 > density_threshold），
   再用 K-means 聚成 K 类，每类取中位数作为共识程序 → 这一步是 cNMF 与普通 NMF 的主要区别；
4. 固定共识程序，重新拟合每个细胞的使用度。
所以 cNMF ≈ "sklearn_fro_varnorm + 共识聚合"。两者对照可以看出共识这一步的作用。

基因：传入统一的 4000 个 HVG（genes_file），不让 cNMF 自己选 HVG。
输出：W = spectra_tpm（基因 × K，TPM 尺度的非负程序谱）；H = 使用度（不按细胞归一）。
      cNMF 的 spectra_tpm 会给出**全部输入基因**的载荷；这里输入本来只有 4000 个 HVG，所以一致。

用法：python -I run_cnmf.py <场景> <K> <种子> <输出目录> [重复分解次数，默认 20]
扩展实验：cNMF_n100 = 100 次重复分解（cNMF 教程常用值）。
每次运行另外用 density_threshold = 0.1 再做一次共识，结果存为附件 W_density0.1.tsv.gz / H_density0.1.tsv.gz。
"""
import sys
import pathlib
import shutil

import numpy as np
import pandas as pd
import anndata as ad
import cnmf
from cnmf import cNMF

from common import load_input, save_result, Timer

# ---- 参数（每项都注明来源）---------------------------------------------------
# v2（2026-12-07）：全部用 cnmf 1.7.1 的默认值（核对自 cNMF.prepare / cNMF.consensus 的函数签名和命令行默认值）。
PARAMS = {
    "n_iter": 100,              # cNMF 默认值：每个 K 重复分解 100 次（v1 误用了 20）
    "density_threshold": 0.5,   # cNMF 默认值（教程建议看密度直方图后再调，常用 0.1；0.1 的结果另存为附件）
    "local_neighborhood_size": 0.3,  # cNMF 默认值
    "beta_loss": "frobenius",   # cNMF 默认值
    "init": "random",           # cNMF 默认值
    "max_NMF_iter": 1000,       # cNMF 默认值：单次分解的迭代上限（内部 tol = 1e-4，solver = mu）
    # 唯一的偏离：基因不由 cNMF 自己选（默认 2000 个 HVG），而是传入所有方法共用的 4000 个 HVG
}


def main():
    scenario, K, seed, out_dir = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), pathlib.Path(sys.argv[4])
    if len(sys.argv) > 5:
        PARAMS["n_iter"] = int(sys.argv[5])
    work = out_dir / "cnmf_work"
    if work.exists():
        sys.exit(f"[停止] {work} 已存在，不覆盖")
    work.mkdir(parents=True)

    # 1) 读数据
    counts, genes, cells, meta = load_input(scenario)

    # 2) 构造输入：cNMF 要求 细胞 × 基因 的原始计数文件（h5ad），以及一份基因名单
    counts_h5ad = work / "counts_cells_x_genes.h5ad"
    ad.AnnData(X=counts.T.tocsr().astype(np.float32),
               obs=pd.DataFrame(index=cells), var=pd.DataFrame(index=genes)).write_h5ad(counts_h5ad)
    genes_file = work / "genes.txt"
    genes_file.write_text("\n".join(genes) + "\n")
    print(f"[输入] 原始计数 {len(cells)} 个细胞 × {len(genes)} 个基因；基因名单固定为这 {len(genes)} 个 HVG")

    # 3) 调用方法：prepare → factorize（n_iter 次）→ combine → consensus
    c = cNMF(output_dir=str(work), name="run")
    with Timer() as t:
        c.prepare(counts_fn=str(counts_h5ad), components=[K], n_iter=PARAMS["n_iter"], seed=seed,
                  genes_file=str(genes_file), num_highvar_genes=len(genes), beta_loss=PARAMS["beta_loss"],
                  init=PARAMS["init"], max_NMF_iter=PARAMS["max_NMF_iter"])
        c.factorize(worker_i=0, total_workers=1)
        c.combine()
        c.consensus(k=K, density_threshold=PARAMS["density_threshold"],
                    local_neighborhood_size=PARAMS["local_neighborhood_size"], show_clustering=False)
    usage, scores, spectra_tpm, _ = c.load_results(K=K, density_threshold=PARAMS["density_threshold"],
                                                   norm_usage=False)
    print(f"[拟合] {PARAMS['n_iter']} 次分解 + 共识，耗时 {t.seconds} 秒")

    # 4) 导出：按我们的基因、细胞顺序重排；cNMF 的列名是程序编号
    W = spectra_tpm.loc[genes].to_numpy(dtype=float)        # 基因 × K
    H = usage.loc[cells].to_numpy(dtype=float).T            # K × 细胞
    info = dict(
        method="cNMF", scenario=scenario, K=K, seed=seed, package=f"cnmf {cnmf.__version__}",
        input_space="raw_counts（cNMF 内部：细胞归一 → 基因缩放到单位方差，不中心化）",
        params=PARAMS, n_iter=None, converged=None,
        objective_name="（cNMF 不输出单一目标值）", objective=None, seconds=t.seconds,
        W_scale="spectra_tpm（TPM 尺度，原样）", H_scale="usage，未按细胞归一（norm_usage=False）",
        note="cNMF 的共识步骤是方法的一部分；各次分解的收敛状态未读取",
    )
    save_result(out_dir, W, H, genes, cells, info)
    scores.loc[genes].to_csv(out_dir / "cnmf_spectra_scores_zscore.tsv.gz", sep="\t")  # 附件：z-score 谱，可为负
    # 附件：density_threshold = 0.1 的共识（同一批分解结果，只改剔除离群程序的阈值）
    c.consensus(k=K, density_threshold=0.1, show_clustering=False)
    u2, _, s2, _ = c.load_results(K=K, density_threshold=0.1, norm_usage=False)
    pd.DataFrame(s2.loc[genes].to_numpy(float), index=genes, columns=[f"P{i+1}" for i in range(K)]).to_csv(out_dir / "W_density0.1.tsv.gz", sep="\t")
    pd.DataFrame(u2.loc[cells].to_numpy(float).T, index=[f"P{i+1}" for i in range(K)], columns=cells).to_csv(out_dir / "H_density0.1.tsv.gz", sep="\t")
    shutil.rmtree(work / "run" / "cnmf_tmp", ignore_errors=True)                        # 删除中间文件，节省空间


if __name__ == "__main__":
    main()
