"""
test_nmf_scoring.py —— 用人工构造的例子检验 nmf_scoring.py（对应计划 9.3 节的 7 个例子）

运行：python -I test_nmf_scoring.py     全部通过时最后一行打印"全部通过"。

构造的数据：6 个患者 × 每人 300 个细胞；4 个互相独立的"真值活性"。
每个患者加一个不同的偏移量，模拟患者间差异。
"""
import sys, pathlib
import numpy as np
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import nmf_scoring as ns

rng = np.random.default_rng(1)
P, N, M = 6, 300, 4
sample = np.repeat(np.arange(P), N)
T = rng.normal(size=(P * N, M))                              # 4 个独立的真值活性（患者内有变化）
noise = lambda s=0.3: rng.normal(scale=s, size=P * N)
patient_effect = rng.normal(scale=3, size=P)[sample]         # 只随患者变化的量

# 零分布：2000 个与真值无关的随机活性向量
Z = rng.normal(size=(P * N, 2000))
R_null, _ = ns.spearman_within(T, Z, sample)
TT, _ = ns.spearman_within(T, T, sample)


def run(B):
    """给定程序活性 B（细胞 × K），返回评分的全部结果。"""
    R, _ = ns.spearman_within(T, B, sample)
    S, r_t, assigned = ns.match(R)
    cal = ns.calibrate(S, *ns.null_distribution(R_null, B.shape[1], 300, np.random.default_rng(0)))
    PP, _ = ns.spearman_within(B, B, sample)
    truth_cls, prog_cls, _, _ = ns.classify(R, cal["tau"], PP, TT, assigned)
    return S, cal, truth_cls, prog_cls


# 例 1：程序 = 真值本身 → 满分，全部恢复
S, cal, tc, pc = run(T.copy())
assert abs(S - 1) < 1e-9 and abs(cal["S_adj"] - 1) < 1e-9 and tc == ["恢复"] * 4, (S, cal, tc)

# 例 2：程序 = 随机向量 → 校准得分在 0 附近；100 次里"全部漏检"占绝大多数
adj = []; n_all_missed = 0
for i in range(100):
    S, cal, tc, pc = run(rng.normal(size=(P * N, 4)))
    adj.append(cal["S_adj"]); n_all_missed += all(c == "漏检" for c in tc)
assert abs(np.mean(adj)) < 0.01, np.mean(adj)
assert n_all_missed >= 70, n_all_missed      # 每个真值 5% 的假命中率，4 个真值全不命中的期望约 81%

# 例 3：只区分患者的程序 → 合并相关高，患者内相关 ≈ 0
truth_p = (T[:, 0] + patient_effect)[:, None]                # 一个带患者差异的真值
prog_p = (patient_effect + noise(1.0))[:, None]              # 程序只携带患者差异
pooled = ns.spearman_pooled(truth_p, prog_p)[0, 0]
within = ns.spearman_within(truth_p, prog_p, sample)[0][0, 0]
assert pooled > 0.6 and abs(within) < 0.1, (pooled, within)
assert ns.eta2(prog_p[:, 0], sample) > 0.8

# 例 4：一个真值被拆成两个互不相关的程序 → 拆分
x1, x2 = rng.normal(size=P * N), rng.normal(size=P * N)
T_bak = T.copy(); T[:, 0] = x1 + x2
R_null, _ = ns.spearman_within(T, Z, sample); TT, _ = ns.spearman_within(T, T, sample)
S, cal, tc, pc = run(np.column_stack([x1, x2, T[:, 1], T[:, 2], T[:, 3]]))
assert tc[0] == "拆分" and tc[1:] == ["恢复"] * 3, tc
T[:] = T_bak; R_null, _ = ns.spearman_within(T, Z, sample); TT, _ = ns.spearman_within(T, T, sample)

# 例 5：两个不相关的真值并成一个程序 → 两个真值都是"被合并"
S, cal, tc, pc = run(np.column_stack([T[:, 0] + T[:, 1], T[:, 2], T[:, 3]]))
assert tc[:2] == ["被合并", "被合并"] and tc[2:] == ["恢复", "恢复"], tc

# 例 6：同一个程序出现两次 → 冗余
S, cal, tc, pc = run(np.column_stack([T[:, 0] + noise(), T[:, 0] + noise(), T[:, 1], T[:, 2], T[:, 3]]))
assert tc[0] == "冗余" and tc[1:] == ["恢复"] * 3, tc

# 例 7：程序数少于真值数 → 没匹配上的真值是"漏检"，得分按 4 个真值平均
S, cal, tc, pc = run(T[:, :2].copy())
# （没有对应程序的真值有约 5% 的机会被偶然命中，这时记为"弱命中"而不是"漏检"）
assert tc[:2] == ["恢复", "恢复"] and all(c in ("漏检", "弱命中") for c in tc[2:]) and abs(S - 0.5) < 1e-9, (tc, S)

# 附加：未匹配的程序只影响程序的类别，不降低得分
S, cal, tc, pc = run(np.column_stack([T, rng.normal(size=(P * N, 3))]))
assert tc == ["恢复"] * 4 and pc.count("未匹配") >= 2 and abs(S - 1) < 1e-9, (tc, pc, S)

# 例 8（v1.2）：通用轴。真值和程序都加上同一条轴 g，随机向量也带着 g。
#   不去轴：随机向量与真值的相关很高（基线偏高）；去掉 g 之后：随机向量的相关回到 0 附近，真值–程序的对应仍在。
g = rng.normal(size=P * N)
Tg = T + 1.5 * g[:, None]; Zg = rng.normal(size=(P * N, 200)) + 1.5 * g[:, None]
raw_null = ns.spearman_within(Tg, Zg, sample)[0].mean()
Tr, Zr = ns.rank_residuals(Tg, g, sample), ns.rank_residuals(Zg, g, sample)
res_null = ns.pearson_within(Tr, Zr, sample)[0].mean()
res_diag = np.diag(ns.pearson_within(Tr, ns.rank_residuals(Tg + 0.3 * rng.normal(size=T.shape), g, sample), sample)[0]).mean()
assert raw_null > 0.4 and abs(res_null) < 0.05 and res_diag > 0.8, (raw_null, res_null, res_diag)

# 例 9（v1.2）：某一列就是通用轴本身 → 残差为 0，相关记 0，不报错
Rg = ns.pearson_within(ns.rank_residuals(g[:, None], g, sample), Tr, sample)[0]
assert np.allclose(Rg, 0, atol=1e-6), Rg

# 例 10（v1.2）：真值冗余阈值是 0.4。两个真值患者内相关约 0.45，一个程序同时命中它们 → 不算"被合并"
ns_T = T.copy(); ns_T[:, 1] = 0.55 * T[:, 0] + rng.normal(size=P * N)
tt = ns.spearman_within(ns_T, ns_T, sample)[0]
assert 0.4 <= tt[0, 1] < 0.5, tt[0, 1]
Rm = ns.spearman_within(ns_T[:, :2], ns_T[:, [0]], sample)[0]
tc10 = ns.classify(Rm, np.array([0.1, 0.1]), np.eye(1), tt[:2, :2])[0]
assert "被合并" not in tc10, tc10

# 例 11（v1.3）：Spearman–Brown 信度
assert np.allclose(ns.spearman_brown([1/3, 0.5, 0.8, -0.2]), [0.5, 2/3, 0.8/0.9, 0.0])

print("全部通过")
