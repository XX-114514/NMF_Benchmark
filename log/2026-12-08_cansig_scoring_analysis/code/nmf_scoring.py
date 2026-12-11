"""
nmf_scoring.py —— 适配 NMF 的评分（计划见 docs/NMF适配评分计划.md）

这个文件只做"活性向量 → 得分"的计算，不读文件、不依赖 scanpy，所以每个函数都能用人工构造的例子测试
（见 test_nmf_scoring.py）。从基因签名或 H 得到活性向量的部分在 t01_trial.py 里。

约定：活性矩阵都是 细胞 × 列 的 numpy 数组；sample 是每个细胞所属的患者（长度 = 细胞数）。
真值有 m 个（记作 t），程序有 K 个（记作 k）。

【设定的来源】（详细记录见 docs/NMF适配评分计划.md 第 10、12 节）
  - 下面所有默认值最初都是 Claude 在 2026-12-08 提出的建议值，不是文献里的标准值。
  - v1.1（试算）：η² > 0.5 或基因 < 20 → 不可评；冗余阈值 0.5；只有"匹配表达量"一种基线。
  - v1.2（本文件现在的状态）：试算发现三个问题后，Claude 提出修改建议，用户在 2026-12-08 决定
      "同时报告两种基线；筛查和冗余按 Claude 推荐的做"。所以：
      · 两种基线都算：匹配表达量（within）、匹配表达量并去掉通用轴（within_noaxis）；
      · η² 和基因数只作标注，可评标准改为"患者内一致性"（COHERENCE_*）；
      · 真值之间的冗余阈值降到 0.4（REDUNDANT_TRUTH），程序之间仍是 0.5（REDUNDANT_PROGRAM）。
    具体数值（0.4、分半次数、95% 分位数等）仍是 Claude 选的，没有逐项经过用户确认。
  - v1.3：v1.2 的可评标准没有筛掉任何真值。用户 2026-12-08 说"可以补做筛查"，Claude 加上信度下限 MIN_RELIABILITY = 0.5。
"""
import numpy as np
from scipy.optimize import linear_sum_assignment
from scipy.stats import rankdata

MIN_CELLS = 50            # 每个患者至少多少个细胞才参加患者内相关
ETA2_PATIENT = 0.5        # 真值的患者解释比例超过它 → 标注"患者主导"（v1.2 起只标注，不排除）
MIN_TRUTH_GENES = 20      # 真值签名的可用基因少于它 → 标注"基因不足"（v1.2 起只标注，不排除）
REDUNDANT_TRUTH = 0.4     # 两个真值的患者内相关 ≥ 它 → 冗余对（v1.1 为 0.5）
REDUNDANT_PROGRAM = 0.5   # 两个程序的患者内相关 ≥ 它 → 冗余
HIT_QUANTILE = 0.95       # 命中阈值 = 最大统计量零分布的这个分位数
SECONDARY_FRAC = 0.5      # "明显命中"的相对门槛：相关值不低于该真值、该程序各自最好命中的这个比例
                          #   （单元测试中发现：不加这一条，刚过阈值的偶然命中会把"恢复"误判为"拆分"或"被合并"）
COHERENCE_SPLITS = 20     # 患者内一致性：把真值基因随机分成两半的次数
COHERENCE_QUANTILE = 0.95 # 真值的一致性要超过随机基因集一致性的这个分位数才算"可评"
MIN_RELIABILITY = 0.5     # v1.3：真值打分的患者内信度（由分半一致性按 Spearman–Brown 公式换算）不低于它才算"可评"
                          #   （Claude 选定。v1.2 只用上一条，结果 26 个真值全部可评，不起筛选作用；用户 12-08 同意补做筛查）


# ------------------------------------------------------------------ 相关
def _corr_cols(A, B):
    """A（n × a）与 B（n × b）各列之间的 Pearson 相关；某列没有变化时，它的相关记 0。"""
    A = A - A.mean(axis=0); B = B - B.mean(axis=0)
    sa = np.sqrt((A ** 2).sum(axis=0)); sb = np.sqrt((B ** 2).sum(axis=0))
    with np.errstate(divide="ignore", invalid="ignore"):
        C = (A.T @ B) / np.outer(sa, sb)
    return np.nan_to_num(C, nan=0.0, posinf=0.0, neginf=0.0)


def spearman_pooled(A, B):
    """全部细胞合并后的 Spearman 相关（CanSig 的做法）。返回 a × b。"""
    return _corr_cols(rankdata(A, axis=0), rankdata(B, axis=0))


def spearman_within(A, B, sample, min_cells=MIN_CELLS):
    """患者内 Spearman 相关：每个患者内部各算一次，再对患者等权平均。返回 (a × b 矩阵, 参加的患者数)。

    例：两个患者，患者 1 内相关 0.8、患者 2 内相关 0.4 → 0.6（不按细胞数加权）。
    """
    sample = np.asarray(sample)
    mats = []
    for s in np.unique(sample):
        idx = sample == s
        if idx.sum() >= min_cells:
            mats.append(spearman_pooled(A[idx], B[idx]))
    if not mats:
        raise ValueError("没有细胞数足够的患者")
    return np.mean(mats, axis=0), len(mats)


def spearman_between(A, B, sample):
    """患者间相关：先算每个患者的平均活性，再在患者之间算 Spearman。"""
    sample = np.asarray(sample)
    groups = np.unique(sample)
    mA = np.vstack([A[sample == s].mean(axis=0) for s in groups])
    mB = np.vstack([B[sample == s].mean(axis=0) for s in groups])
    return spearman_pooled(mA, mB)


def rank_residuals(X, g, sample, min_cells=MIN_CELLS):
    """去掉通用轴：每个患者内，把 X 的各列和 g 都转成秩，再从 X 的秩里回归掉 g 的秩（线性）。

    返回与 X 同形状的残差矩阵；细胞数不足的患者整行为 NaN（pearson_within 会跳过）。
    对残差算患者内 Pearson 相关，就是"控制了 g 的患者内偏 Spearman 相关"。
    例：X 的某一列就等于 g → 残差全为 0，它与任何东西的相关记 0。
    """
    X = np.asarray(X, dtype=float); g = np.asarray(g, dtype=float); sample = np.asarray(sample)
    out = np.full(X.shape, np.nan)
    for s in np.unique(sample):
        idx = sample == s
        if idx.sum() < min_cells:
            continue
        R = rankdata(X[idx], axis=0); R = R - R.mean(axis=0)
        r = rankdata(g[idx]); r = r - r.mean()
        out[idx] = R - np.outer(r, R.T @ r / (r @ r)) if (r @ r) > 0 else R
    return out


def pearson_within(A, B, sample, min_cells=MIN_CELLS):
    """患者内 Pearson 相关，对患者等权平均（用于 rank_residuals 的输出）。返回 (a × b 矩阵, 患者数)。"""
    sample = np.asarray(sample)
    mats = []
    for s in np.unique(sample):
        idx = sample == s
        if idx.sum() >= min_cells and not np.isnan(A[idx]).any() and not np.isnan(B[idx]).any():
            mats.append(_corr_cols(A[idx], B[idx]))
    if not mats:
        raise ValueError("没有细胞数足够的患者")
    return np.mean(mats, axis=0), len(mats)


def eta2(x, sample):
    """x 的方差中能被患者身份解释的比例（0–1）。例：每个患者内 x 都是常数 → 1。"""
    x = np.asarray(x, dtype=float); sample = np.asarray(sample)
    total = ((x - x.mean()) ** 2).sum()
    if total == 0:
        return 0.0
    between = sum((sample == s).sum() * (x[sample == s].mean() - x.mean()) ** 2 for s in np.unique(sample))
    return float(between / total)


# ------------------------------------------------------------------ 匹配与原始得分
def match(R):
    """全局最优一对一匹配。R：m × K 的相关矩阵（负值先记 0）。

    返回 (S, r_t, assigned)：S = 匹配值对 m 个真值的平均；r_t[t] = 真值 t 的匹配值（没匹配上为 0）；
    assigned[t] = 匹配到的程序编号（没匹配上为 -1）。
    """
    C = np.clip(R, 0, None)
    m, K = C.shape
    rows, cols = linear_sum_assignment(-C)
    r_t = np.zeros(m); assigned = np.full(m, -1)
    r_t[rows] = C[rows, cols]; assigned[rows] = cols
    return float(r_t.sum() / m), r_t, assigned


# ------------------------------------------------------------------ 零分布
def null_distribution(R_null, K, n_draws=1000, rng=None):
    """由"随机活性向量与真值的相关矩阵" R_null（m × N）构造零分布。

    每次从 N 个随机向量里不放回地抽 K 个，当作一次有 K 个程序的随机运行：
      S_null[i]      = 这次随机运行的原始得分（与 match 的算法相同）；
      max_null[i, t] = 这 K 个随机向量里与真值 t 相关最高的那个值（最大统计量）。
    """
    rng = rng or np.random.default_rng(0)
    m, N = R_null.shape
    S_null = np.zeros(n_draws); max_null = np.zeros((n_draws, m))
    C = np.clip(R_null, 0, None)
    for i in range(n_draws):
        sub = C[:, rng.choice(N, size=K, replace=False)]
        S_null[i] = match(sub)[0]
        max_null[i] = sub.max(axis=1)
    return S_null, max_null


def calibrate(S, S_null, max_null):
    """把原始得分换算成相对于零分布的量。

    S_adj = (S − μ0) / (1 − μ0)：0 = 随机水平，1 = 完全恢复（与调整兰德指数的拉伸方式相同）；
    tau[t] = 真值 t 的命中阈值（最大统计量零分布的 95% 分位数）。
    """
    mu0, sd0 = float(S_null.mean()), float(S_null.std(ddof=1))
    return dict(S=S, mu0=mu0, sd0=sd0, S_adj=(S - mu0) / (1 - mu0), z=(S - mu0) / sd0 if sd0 > 0 else np.nan,
                p_emp=float(((S_null >= S).sum() + 1) / (len(S_null) + 1)),
                tau=np.quantile(max_null, HIT_QUANTILE, axis=0))


# ------------------------------------------------------------------ 失败分类
def classify(R, tau, PP, TT, assigned=None):
    """把每个真值和每个程序归类。

    R：m × K 患者内相关；tau：长度 m 的命中阈值；PP：K × K 程序之间的患者内相关；
    TT：m × m 真值之间的患者内相关；assigned：match 的匹配结果（这里不用，保留接口）。

    两级命中：
      命中      R[t, k] > tau[t]（超出同一 K 下随机基因集的 95% 分位数）；
      明显命中  命中，并且 R[t, k] 不低于"真值 t 的最好命中"的一半，也不低于"程序 k 的最好命中"的一半。
                第二个条件排除这样的情况：程序 k 主要跟随另一个真值，只是顺带略微超过了 t 的阈值。

    真值的类别（按顺序判定，先满足哪条算哪条）：
      漏检    没有程序命中它；
      弱命中  有程序命中它，但没有明显命中（超出随机水平，但那些程序主要跟随别的真值）；
      被合并  明显命中它的最好的程序，同时明显命中另一个与它不冗余的真值（TT < REDUNDANT_TRUTH）；
      拆分    有 ≥ 2 个程序明显命中它，其中至少一对程序彼此不冗余（PP < REDUNDANT_PROGRAM）；
      冗余    有 ≥ 2 个程序明显命中它，且它们两两冗余（PP ≥ REDUNDANT_PROGRAM）；
      恢复    恰好 1 个程序明显命中它，且这个程序没有明显命中别的不冗余真值。
    程序的类别：已匹配（至少明显命中一个真值）/ 未匹配。未匹配不算错误。
    返回 (真值类别, 程序类别, 命中矩阵, 明显命中矩阵)。
    """
    m, K = R.shape
    hit = R > tau[:, None]
    Rh = np.where(hit, R, 0.0)
    strong = hit & (R >= SECONDARY_FRAC * Rh.max(axis=1, keepdims=True)) & (R >= SECONDARY_FRAC * Rh.max(axis=0, keepdims=True))
    truth_cls = []
    for t in range(m):
        if not hit[t].any():
            truth_cls.append("漏检"); continue
        ks = np.flatnonzero(strong[t])
        if len(ks) == 0:
            truth_cls.append("弱命中"); continue
        best = ks[np.argmax(R[t, ks])]
        others = [u for u in np.flatnonzero(strong[:, best]) if u != t and TT[t, u] < REDUNDANT_TRUTH]
        if others:
            truth_cls.append("被合并")
        elif len(ks) >= 2:
            sub = PP[np.ix_(ks, ks)]
            off = sub[~np.eye(len(ks), dtype=bool)]
            truth_cls.append("拆分" if (off < REDUNDANT_PROGRAM).any() else "冗余")
        else:
            truth_cls.append("恢复")
    prog_cls = ["已匹配" if strong[:, k].any() else "未匹配" for k in range(K)]
    return truth_cls, prog_cls, hit, strong


# ------------------------------------------------------------------ 真值的信度
def spearman_brown(r_half):
    """分半相关 → 整个签名打分的信度：2r / (1 + r)。负的分半相关记 0。

    例：两半的相关 0.33 → 信度 0.5；0.5 → 0.67；0.8 → 0.89。
    含义：信度是"同一个程序再测一次"能得到的相关的上限的平方；信度 0.5 时，任何程序与这个真值的相关最多约 0.71。
    """
    r = np.clip(np.asarray(r_half, dtype=float), 0, None)
    return 2 * r / (1 + r)
