"""
run_sklearn.py —— scikit-learn NMF 的三个变体（同一个求解器，只改一个因素，便于对照）

  变体名                  输入                                损失         原理轴上的位置
  sklearn_fro            CP10k                               Frobenius    β = 2，不加权
  sklearn_kl             CP10k                               KL           β = 1（泊松似然），不加权
  sklearn_fro_varnorm    CP10k，再把每个基因缩放到单位方差    Frobenius    β = 2，按 1/σ² 给基因加权

三者用同一份输入、同一个 K、同一个种子，所以：
  sklearn_fro vs sklearn_kl          → 只看"损失函数"的影响；
  sklearn_fro vs sklearn_fro_varnorm → 只看"基因加权（缩放）"的影响。

为什么把三个变体放在一个脚本里：它们只差两行（输入是否缩放、beta_loss），放在一起更容易对照。

用法：python -I run_sklearn.py <场景> <变体名> <K> <种子> <输出目录>
"""
import sys

import numpy as np
from sklearn.decomposition import NMF
import sklearn

from common import load_input, to_cp10k, scale_genes_unit_variance, save_result, Timer

# ---- 参数（每项都注明来源）---------------------------------------------------
PARAMS = {
    "init": "random",      # 本项目设定：T/NK 预实验发现默认的 nndsvda 是确定性初始化，
                           #   不同种子得到完全相同的结果；用 random 才能让种子真正起作用
    "tol": 1e-4,           # scikit-learn 默认值
}
VARIANTS = {
    #  变体名               beta_loss              solver   是否按基因缩放   max_iter
    "sklearn_fro":         ("frobenius",          "cd",    False,         1000),  # 1000 沿用 T/NK 预实验
    "sklearn_kl":          ("kullback-leibler",   "mu",    False,         1000),  # KL 只能用乘法更新（mu）
    "sklearn_fro_varnorm": ("frobenius",          "cd",    True,          1000),
    # 扩展实验：第一批中 sklearn_fro 在 1000 次内全部未收敛，用 5000 次检查迭代预算的影响
    "sklearn_fro_long":    ("frobenius",          "cd",    False,         5000),
}


def main():
    scenario, variant, K, seed, out_dir = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
    beta_loss, solver, scale_genes, max_iter = VARIANTS[variant]
    params = dict(PARAMS, max_iter=max_iter)

    # 1) 读数据
    counts, genes, cells, meta = load_input(scenario)

    # 2) 构造输入：CP10k（文库大小来自全部基因）；varnorm 变体再把每个基因缩放到单位方差
    X = to_cp10k(counts, meta["library_size_allgenes"].to_numpy())
    gene_sd = None
    if scale_genes:
        X, gene_sd = scale_genes_unit_variance(X)
    print(f"[输入] {variant}：{X.shape[0]} 个基因 × {X.shape[1]} 个细胞，CP10k，按基因缩放 = {scale_genes}")

    # 3) 调用方法。sklearn 的约定是 样本 × 特征，所以传入 X 的转置（细胞 × 基因）：
    #    X.T ≈ U V，其中 U（细胞 × K）= H.T，V（K × 基因）= W.T
    model = NMF(n_components=K, beta_loss=beta_loss, solver=solver, random_state=seed, **params)
    with Timer() as t:
        U = model.fit_transform(X.T.tocsr())
    W = model.components_.T          # 基因 × K
    H = U.T                          # K × 细胞
    converged = model.n_iter_ < max_iter
    print(f"[拟合] 迭代 {model.n_iter_} 次，{'已收敛' if converged else '未收敛（用满迭代上限）'}，耗时 {t.seconds} 秒")

    # 4) 导出：varnorm 变体的 W 处在"缩放后"的空间里，这里**不**乘回标准差，
    #    原样保存，并在 run_info 里记录 gene_sd，需要时可以换算。
    info = dict(
        method=variant, scenario=scenario, K=K, seed=seed,
        package=f"scikit-learn {sklearn.__version__}",
        input_space="cp10k_unit_variance_genes" if scale_genes else "cp10k",
        beta_loss=beta_loss, solver=solver, params=params,
        n_iter=int(model.n_iter_), converged=bool(converged),
        objective_name=f"sklearn reconstruction_err_（{beta_loss}）",
        objective=float(model.reconstruction_err_),
        seconds=t.seconds,
        W_scale="原样（varnorm 变体处在单位方差基因空间）" if scale_genes else "原样",
        gene_sd_saved=gene_sd is not None,
    )
    save_result(out_dir, W, H, genes, cells, info)
    if gene_sd is not None:
        np.savetxt(f"{out_dir}/gene_sd.txt", gene_sd)


if __name__ == "__main__":
    main()
