"""
run_schpf.py —— scHPF（单细胞层次泊松分解，Levitin et al. 2019；simslab/scHPF 0.5.0）

scHPF 在做什么（原理轴上的位置）
------------------------------
模型：X_cg ~ Poisson(Σ_k θ_ck β_gk)；θ（细胞 × K）和 β（基因 × K）有伽马先验，
每个细胞、每个基因还各有一个"容量"变量（ξ_c、η_g），吸收测序深度和基因表达水平的差异。
用变分推断求后验。所以 scHPF 是"泊松似然 + 层次伽马先验（稀疏）+ 贝叶斯推断"：
与 fastTopics / sklearn_kl 同为泊松族，区别在先验和推断方式；与 CoGAPS 同为贝叶斯，区别在似然。

输入：原始计数（必须是整数），所有方法共用的 4000 个 HVG。
输出：W = E[β]（基因 × K），H = E[θ]ᵀ（K × 细胞），满足 E[X] = Hᵀ Wᵀ（线性重构）。
      scHPF 推荐用来排序基因的 gene_score（= E[β] × E[η]）和 cell_score 另存为附件。

参数：全部用 scHPF 0.5.0 的默认值（核对自 scHPF.__init__ 和 run_trials 的函数签名）。
用法：python -I run_schpf.py <场景> <K> <种子> <输出目录>
"""
import sys

import numpy as np
import pandas as pd
import schpf
from schpf import run_trials

from common import load_input, save_result, save_cells_by_k, Timer

# ---- 参数（全部是 scHPF 默认值）----------------------------------------------
PARAMS = {
    "ntrials": 5,             # run_trials 默认值：5 个随机起点，取最终 loss 最小的
    "min_iter": 30,           # 默认值
    "max_iter": 1000,         # 默认值
    "check_freq": 10,         # 默认值：每 10 次迭代算一次 loss
    "epsilon": 0.001,         # 默认值：loss 相对变化（百分比）连续两次小于它就停
    "better_than_n_ago": 5,   # 默认值：loss 比 5 次检查前更差也停
    # 先验超参数 a = 0.3、c = 0.3、ap = cp = 1 也是默认值（由 scHPF 类自己设定）
}


def main():
    scenario, K, seed, out_dir = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]

    # 1) 读数据；2) 构造输入：细胞 × 基因 的整数计数（COO 稀疏格式，scHPF 的约定）
    counts, genes, cells, meta = load_input(scenario)
    assert np.allclose(counts.data, np.round(counts.data)), "scHPF 只接受整数计数"
    X = counts.T.tocoo().astype(np.int64)
    print(f"[输入] 原始计数，{X.shape[0]} 个细胞 × {X.shape[1]} 个基因")

    # 3) 调用方法。scHPF 只用 numpy 的全局随机数，所以先设种子
    np.random.seed(seed)
    with Timer() as t:
        model = run_trials(X, nfactors=K, verbose=False, **PARAMS)
    loss = np.asarray(model.loss, dtype=float)
    n_iter = (len(loss) - 1) * PARAMS["check_freq"]        # 最后一次检查 loss 时的迭代号
    converged = n_iter < PARAMS["max_iter"]                # 没有用满迭代上限 = 按 scHPF 自己的规则停止
    print(f"[拟合] {PARAMS['ntrials']} 个起点取最优；最优起点迭代 {n_iter} 次，"
          f"{'已停止（未用满上限）' if converged else '用满迭代上限'}，最终 loss {loss[-1]:.6g}，耗时 {t.seconds} 秒")

    # 4) 导出
    W = np.asarray(model.beta.e_x, dtype=float)            # 基因 × K
    H = np.asarray(model.theta.e_x, dtype=float).T         # K × 细胞
    info = dict(
        method="scHPF", scenario=scenario, K=K, seed=seed, package=f"schpf {schpf.__version__}",
        input_space="raw_counts", params=PARAMS, n_iter=int(n_iter), converged=bool(converged),
        objective_name="scHPF loss：非零元素的平均负泊松对数似然（越小越好）", objective=float(loss[-1]),
        seconds=t.seconds, W_scale="E[β] 原样（未乘基因容量 η）", H_scale="E[θ] 原样（未乘细胞容量 ξ）",
        note="5 个起点中 loss 最小的一个；gene_score / cell_score 另存为附件",
    )
    save_result(out_dir, W, H, genes, cells, info)
    names = [f"P{k + 1}" for k in range(K)]
    pd.DataFrame(model.gene_score(), index=genes, columns=names).to_csv(f"{out_dir}/schpf_gene_score.tsv.gz", sep="\t")
    save_cells_by_k(f"{out_dir}/schpf_cell_score_cells_x_K.tsv.gz", model.cell_score(), cells, names)   # tb_atlas 版：细胞 × K 长表
    np.savetxt(f"{out_dir}/schpf_loss_history.txt", loss)


if __name__ == "__main__":
    main()
