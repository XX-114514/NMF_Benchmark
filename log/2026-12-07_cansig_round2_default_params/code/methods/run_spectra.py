"""
run_spectra.py —— Spectra（Kunes et al. 2023；scSpectra 0.2.1）—— **半监督方法，单独一条轨道**

Spectra 在做什么（原理轴上的位置）
--------------------------------
Spectra 不是纯粹的无监督分解：它要求事先给一批基因集（先验），把"同一基因集里的基因倾向于属于同一个因子"
写成图先验，和重构损失一起优化：
    总损失 = λ × 泊松型重构损失（输入 log1p(CP10k)） + 基因集图项
前 L-1 个因子各对应一个基因集（但基因可以进出，不是硬约束），最后一个因子留给基因集之外的基因。
所以它在原理轴上是"先验知识"这一维，其他方法在这一维上都是 0。

**与其他方法不可直接比较的两点（解读时必须记住）**
1. 用了外部先验。先验是 MSigDB Hallmark 的 50 个基因集（2025.1.Hs），在运行之前冻结，
   与 CanSig 的真值签名无关（没有用任何真值签名或其来源文献的基因集），因此不构成信息泄漏；
   但 Hallmark 里的缺氧、EMT、干扰素等通路与部分真值签名的生物学相近，这正是半监督方法的优势来源。
2. Spectra 的默认用法要求细胞类型标注（use_cell_types = True）。这里只有恶性细胞一种类型，
   所以只能用 use_cell_types = False 的全局模式。

参数：除 use_cell_types 外，全部用 est_spectra 的默认值（lam = 0.01、delta = 0.001、rho = 0.001、
kappa = None、use_weights = True、filter_sets = True、clean_gs = True、min_gs_num = 3、num_epochs = 10000、
学习率表 [1, 0.5, 0.1, 0.01, 0.001, 0.0001]）。
与 est_spectra 的两处差别（为了和其他方法用同一批基因、同一个 K）：
  - 基因固定为共用的 4000 个 HVG（est_spectra 默认会把基因集里的基因并进来）；
  - L = K：filter_sets 按 Spectra 自己的规则只保留与数据最相干的 K-1 个基因集。
训练循环直接调用 Spectra 自己的 SPECTRA_Model.train()。

输出：W = softmax(θ) ⊙ (sigmoid(gene_scaling) + δ)（基因 × K），H = exp(α)ᵀ（K × 细胞），
      W H 是对输入 log1p(CP10k) 的线性重构；Spectra 自己发布的 factors / cell_scores 另存为附件。

用法：python -I run_spectra.py <场景> <K> <种子> <输出目录> [num_epochs，仅用于试跑]
"""
import sys
import types
import importlib.resources

import numpy as np
import pandas as pd
import torch

from common import load_input, to_cp10k, save_result, Timer, ROOT

# Spectra 0.2.1 导入时需要 pkg_resources（只用来定位自带的数据文件），而当前环境的 setuptools 已不提供。
# 这里临时放一个只含 resource_filename 的替身，不改动环境。
try:
    import pkg_resources  # noqa: F401
except ImportError:
    _shim = types.ModuleType("pkg_resources")
    _shim.resource_filename = lambda pkg, name: str(importlib.resources.files(pkg).joinpath(name))
    sys.modules["pkg_resources"] = _shim
from Spectra import Spectra as S              # noqa: E402
from Spectra import initialization            # noqa: E402
import importlib.metadata                     # noqa: E402

PRIOR_FILE = ROOT / "data/priors/msigdb_hallmark_human_2025.1.tsv"   # 冻结的先验：50 个 Hallmark 基因集

# ---- 参数（除注明外全部是 est_spectra 的默认值）--------------------------------
PARAMS = {
    "use_cell_types": False,   # 偏离默认：只有恶性细胞一种类型，无法使用细胞类型模式
    "lam": 0.01, "delta": 0.001, "rho": 0.001, "kappa": None, "use_weights": True,
    "filter_sets": True, "min_gs_num": 3, "num_epochs": 10000,
}


def main():
    scenario, K, seed, out_dir = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    if len(sys.argv) > 5:
        PARAMS["num_epochs"] = int(sys.argv[5])
    torch.set_num_threads(int(__import__("os").environ.get("OMP_NUM_THREADS", "1")))

    # 1) 读数据；2) 构造输入：log1p(CP10k)，稠密（Spectra 的约定：细胞 × 基因）
    counts, genes, cells, meta = load_input(scenario)
    X = np.log1p(to_cp10k(counts, meta["library_size_allgenes"].to_numpy()).T.toarray()).astype(np.float32)
    print(f"[输入] log1p(CP10k)，{X.shape[0]} 个细胞 × {X.shape[1]} 个基因（稠密）")

    # 3) 先验：只保留落在 4000 个 HVG 里的基因，少于 min_gs_num 个基因的集合丢弃（est_spectra 的 clean_gs 规则）
    prior = pd.read_csv(PRIOR_FILE, sep="\t")
    gene_set = set(genes)
    gs = {}
    for name, sub in prior.groupby("gs_name"):
        inside = [g for g in sub["gene_symbol"].unique() if g in gene_set]
        if len(inside) >= PARAMS["min_gs_num"]:
            gs[name] = inside
    word2id = {g: i for i, g in enumerate(genes)}
    # filter_sets：按 Spectra 的初始化相干分数，只保留分数最高的 K-1 个基因集（最后一个因子留给集合外的基因）
    init_scores = initialization.compute_init_scores_noct(gs, word2id, torch.Tensor(X))
    keep = [k for k, _ in sorted(init_scores.items(), key=lambda kv: kv[1])][-(K - 1):] if K > 1 else []
    gs_used = {k: gs[k] for k in gs if k in keep}
    print(f"[先验] Hallmark {prior['gs_name'].nunique()} 个基因集 → HVG 内可用 {len(gs)} 个 → 保留 {len(gs_used)} 个："
          f"{', '.join(n.replace('HALLMARK_', '') for n in gs_used)}")

    # 4) 调用方法：与 est_spectra 相同的建模、初始化和训练
    torch.manual_seed(seed)
    np.random.seed(seed)
    with Timer() as t:
        model = S.SPECTRA_Model(X=X, labels=None, L=K, vocab=list(genes), gs_dict=gs_used,
                                use_weights=PARAMS["use_weights"], lam=PARAMS["lam"], delta=PARAMS["delta"],
                                kappa=PARAMS["kappa"], rho=PARAMS["rho"], use_cell_types=False)
        model.initialize(gs_used, word2id, X, init_scores)
        model.train(X=X, labels=None, num_epochs=PARAMS["num_epochs"])
    im = model.internal_model
    with torch.no_grad():
        final_loss = float(im.loss_no_cell_types(torch.Tensor(X)).item())
        W = (torch.softmax(im.theta, dim=1) * (torch.sigmoid(im.gene_scaling) + im.delta)[:, None]).double().numpy()
        H = torch.exp(im.alpha).double().numpy().T
    print(f"[拟合] 最终总损失 {final_loss:.6g}，耗时 {t.seconds} 秒")

    # 5) 导出。每个因子对应哪个基因集记在 run_info 里（最后一个因子不对应基因集）
    factor_prior = list(gs_used.keys()) + ["（自由因子）"] * (K - 1 - len(gs_used)) + ["（基因集之外的基因）"]
    info = dict(
        method="Spectra", scenario=scenario, K=K, seed=seed,
        package=f"scSpectra {importlib.metadata.version('scSpectra')}", input_space="log1p_cp10k",
        params=PARAMS, n_iter=None, converged=None,
        objective_name="Spectra 总损失（λ × 重构 + 基因集图项；越小越好）", objective=final_loss, seconds=t.seconds,
        W_scale="softmax(θ) ⊙ (sigmoid(gene_scaling) + δ)", H_scale="exp(α)",
        track="semi_supervised：使用了外部先验（MSigDB Hallmark），不与无监督方法直接排名",
        prior_file=str(PRIOR_FILE), n_gene_sets_available=len(gs), factor_prior=factor_prior,
        note="Spectra 的训练在学习率表用完或达到 num_epochs 时停止，库本身不报告是哪一种",
    )
    save_result(out_dir, W, H, genes, cells, info)
    names = [f"P{k + 1}" for k in range(K)]
    pd.DataFrame(np.asarray(model.factors).T, index=genes, columns=names).to_csv(f"{out_dir}/spectra_factors.tsv.gz", sep="\t")
    pd.DataFrame(np.asarray(model.cell_scores).T, index=names, columns=cells).to_csv(f"{out_dir}/spectra_cell_scores.tsv.gz", sep="\t")


if __name__ == "__main__":
    main()
