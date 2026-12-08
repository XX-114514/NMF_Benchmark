"""
x01_per_patient_metaprograms.py —— 探索性验证："先按患者分别分解、再合并成元程序"是不是得分高的原因？

背景（2026-12-08）：新评分下领先的方法（CanSig 的整合类方法、GeneNMF）都是先按患者分别处理再合并。
Claude 的推测：起作用的是这种流程，而不是分解算法本身。用户同意先验证。
本脚本的设计（两条对照臂、合并规则、所有数值）都是 Claude 定的，是探索性检验，不是正式方法。

做法：同一个求解器（scikit-learn NMF，Frobenius 和 KL 各做一遍）、同一份输入（CP10k，4000 个高变基因）、同一个合并规则，只改"程序从哪里来"：
  臂 P（perpatient）  每个患者（≥ 50 个细胞）单独分解，k = 4–9（默认初始化 nndsvda，迭代上限 2000）；
  臂 Q（pooled）      全部细胞合并分解，直接用第二轮已有的运行：k = 4–9 × 种子 1–10。
  两臂的差别 = "按患者分别分解"的作用；臂 Q 与单次合并运行的差别 = "多个 K、多个种子合并"的作用。
合并规则（两臂相同）：
  1 每个程序取特异性最高的 50 个基因（特异性 = 该程序的归一化载荷相对同一次运行内各程序平均值的 log2 比，与 s05 相同）；
  2 程序之间的距离 = 1 − Jaccard（两个基因集的交集 / 并集），平均连接层次聚类；
  3 要 n 个元程序时：把树切成 c = n, n+1, … 类，直到有 n 个"稳健类"为止，取覆盖面最大的 n 个。
    稳健类 = 成员来自至少 2 个且不少于 25% 的来源（臂 P 的来源是患者，臂 Q 的来源是运行）；
  4 元程序的签名 = 在成员程序的前 50 基因里出现比例最高的 50 个基因（并列时看平均特异性）。
输出：runs_explore/<场景>/sklearn_<fro|kl>_<perpatient|pooled>_mp/seed1/n<n>/metasigs.csv（格式与 GeneNMF 的相同），n = 2–12；
      同目录 mp_info.tsv 记录每个元程序的成员数和覆盖面。

用法：python -I x01_per_patient_metaprograms.py <场景>
"""
import sys
import pathlib

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import pdist
from sklearn.decomposition import NMF

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / "methods"))
from common import load_input, to_cp10k, ROOT

KS_FIT = range(4, 10)        # 每个患者 / 每次合并运行用的 k
NS = range(2, 13)            # 要输出的元程序个数
MIN_CELLS, N_TOP, MIN_COVERAGE, EPS = 50, 50, 0.25, 1e-12
LOSS = {"fro": ("frobenius", "cd"), "kl": ("kullback-leibler", "mu")}


def top_specific(W):
    """W（基因 × k，numpy）→ 每个程序特异性最高的 50 个基因的下标（k × 50）和特异性矩阵。"""
    Wn = W / (W.sum(axis=0, keepdims=True) + EPS)
    spec = np.log2((Wn + EPS) / (Wn.mean(axis=1, keepdims=True) + EPS))
    return np.argsort(-spec, axis=0)[:N_TOP].T, spec


def metaprograms(member, source, spec_cols, n_genes, n):
    """member：程序 × 基因 的 0/1 矩阵（前 50 基因）；source：每个程序的来源。返回 (签名基因下标列表, 信息表)。"""
    Z = linkage(pdist(member.astype(bool), metric="jaccard"), method="average")
    n_src = len(set(source)); source = np.asarray(source)
    best = []
    for c in range(n, min(len(member), 8 * n) + 1):
        lab = fcluster(Z, c, criterion="maxclust")
        robust = []
        for l in np.unique(lab):
            idx = np.flatnonzero(lab == l); cov = len(set(source[idx]))
            if cov >= 2 and cov / n_src >= MIN_COVERAGE:
                robust.append((cov, len(idx), idx))
        if len(robust) > len(best):
            best = robust
        if len(robust) >= n:
            break
    best = sorted(best, key=lambda x: (-x[0], -x[1]))[:n]
    sigs, info = [], []
    for cov, size, idx in best:
        freq = member[idx].mean(axis=0); mean_spec = spec_cols[idx].mean(axis=0)
        sigs.append(np.lexsort((-mean_spec, -freq))[:N_TOP])
        info.append(dict(n_programs=size, n_sources=cov, coverage=cov / n_src, mean_top_gene_frequency=float(np.sort(freq)[-N_TOP:].mean())))
    return sigs, pd.DataFrame(info)


def main():
    scenario = sys.argv[1]
    counts, genes, cells, meta = load_input(scenario)
    X = to_cp10k(counts, meta["library_size_allgenes"].to_numpy()).tocsc()
    genes = np.array(genes); sample = meta["sample"].astype(str).to_numpy()
    patients = [s for s in np.unique(sample) if (sample == s).sum() >= MIN_CELLS]
    for loss, (beta, solver) in LOSS.items():
        arms = {}
        # 臂 P：逐患者分解
        tops, specs, src = [], [], []
        for s in patients:
            Xs = X[:, np.flatnonzero(sample == s)].T.tocsr()
            for k in KS_FIT:
                m = NMF(n_components=k, beta_loss=beta, solver=solver, max_iter=2000, random_state=1)
                m.fit(Xs)
                t, sp_ = top_specific(m.components_.T)
                tops += list(t); specs += list(sp_.T); src += [s] * k
            print(f"[{loss}] 患者 {s}：{(sample == s).sum()} 个细胞，完成", flush=True)
        arms["perpatient"] = (tops, specs, src)
        # 臂 Q：已有的合并运行
        tops, specs, src = [], [], []
        for k in KS_FIT:
            for seed in range(1, 11):
                d = ROOT / "runs" / scenario / f"sklearn_{loss}" / f"K{k}_s{seed}"
                if (d / "check.json").exists():
                    W = pd.read_csv(d / "W.tsv.gz", sep="\t", index_col=0).loc[genes].to_numpy()
                    t, sp_ = top_specific(W)
                    tops += list(t); specs += list(sp_.T); src += [f"K{k}_s{seed}"] * k
        arms["pooled"] = (tops, specs, src)
        for arm, (tops, specs, src) in arms.items():
            member = np.zeros((len(tops), len(genes)), dtype=np.uint8)
            for i, t in enumerate(tops):
                member[i, t] = 1
            spec_cols = np.vstack(specs)
            out = ROOT / "runs_explore" / scenario / f"sklearn_{loss}_{arm}_mp" / "seed1"
            infos = []
            for n in NS:
                sigs, info = metaprograms(member, src, spec_cols, len(genes), n)
                (out / f"n{n}").mkdir(parents=True, exist_ok=True)
                pd.DataFrame({f"MP{i + 1}": genes[g] for i, g in enumerate(sigs)}).to_csv(out / f"n{n}" / "metasigs.csv", index=False)
                infos.append(info.assign(n_requested=n, n_obtained=len(sigs)))
            pd.concat(infos).to_csv(out / "mp_info.tsv", sep="\t", index=False)
            print(f"[{loss} / {arm}] {len(tops)} 个程序，{len(set(src))} 个来源 → {out}", flush=True)


if __name__ == "__main__":
    main()
