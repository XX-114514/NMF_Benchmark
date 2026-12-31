"""
describe_run.py —— 检查一次运行的输出，并写一份给人看的「说明.md」

对每个运行目录做以下检查（任何一项不通过都写进说明，不会静默忽略）：
  - W.tsv.gz、H_cells_x_K.tsv.gz（细胞 × K 的长表）、run_info.json 都存在；
  - W 为 基因 × K、H 为 K × 细胞，基因和细胞名单与统一输入完全一致；
  - 没有 NaN / Inf；没有负值（log1pNMF 的链接尺度载荷也应非负）；
  - 每个程序（W 的列）不是全零；每个细胞的使用度（H 的列）不全为零的比例。

用法：python -I describe_run.py <运行目录> <场景>
"""
import sys
import json
import pathlib

import numpy as np
import pandas as pd

ROOT = pathlib.Path("<NMFBENCH_ROOT>/tb_atlas")


def main():
    run_dir, scenario = pathlib.Path(sys.argv[1]), sys.argv[2]
    lines, problems = [], []
    info = json.loads((run_dir / "run_info.json").read_text())
    W = pd.read_csv(run_dir / "W.tsv.gz", sep="\t", index_col=0)
    H = pd.read_csv(run_dir / "H_cells_x_K.tsv.gz", sep="\t", index_col=0, dtype={"cell": str}).T   # 转回 K × 细胞

    inp = ROOT / "data/inputs" / scenario
    genes = (inp / "genes.txt").read_text().split()
    cells = (inp / "cells.txt").read_text().split()

    # ---- 检查 ----
    if list(W.index) != genes:
        problems.append("W 的基因名单或顺序与统一输入不一致")
    if list(H.columns) != cells:
        problems.append("H 的细胞名单或顺序与统一输入不一致")
    if list(H.index) != list(W.columns):
        problems.append("H 的程序名与 W 不一致")
    if W.shape[1] != H.shape[0]:
        problems.append(f"W 的程序数 {W.shape[1]} 与 H 的程序数 {H.shape[0]} 不一致")
    for name, M in (("W", W.to_numpy()), ("H", H.to_numpy())):
        if not np.all(np.isfinite(M)):
            problems.append(f"{name} 含 NaN 或 Inf")
        if np.any(M < -1e-10):
            problems.append(f"{name} 含负值（最小值 {M.min():.3g}）")
    zero_programs = int((W.to_numpy().sum(axis=0) == 0).sum())
    if zero_programs:
        problems.append(f"{zero_programs} 个程序的 W 列全为零")
    frac_cells_nonzero = float((H.to_numpy().sum(axis=0) > 0).mean())

    # ---- 写说明 ----
    lines.append(f"# 运行说明：{info.get('method')} · {scenario} · K = {info.get('K')} · 种子 {info.get('seed')}\n")
    lines.append(f"- **检查结果**：{'全部通过' if not problems else '有问题，见下'}")
    for p in problems:
        lines.append(f"  - ⚠️ {p}")
    lines.append(f"- **软件**：{info.get('package')}")
    lines.append(f"- **输入空间**：{info.get('input_space')}")
    lines.append(f"- **输入矩阵**：{len(genes)} 个基因 × {len(cells)} 个细胞（全量图谱细胞 × 按来源分批选出的 4000 个 HVG）")
    lines.append(f"- **参数**：`{json.dumps(info.get('params'), ensure_ascii=False)}`")
    lines.append(f"- **迭代次数**：{info.get('n_iter')}；**是否收敛**：{info.get('converged')}")
    lines.append(f"- **目标值**：{info.get('objective_name')} = {info.get('objective')}")
    lines.append(f"- **耗时**：{info.get('seconds')} 秒（只算拟合，不含读数据和写结果）；**峰值内存**：{info.get('peak_rss_mb')} MB；"
                 f"线程 {info.get('threads')}，节点 {info.get('host')}，作业 {info.get('slurm_array_job')}_{info.get('slurm_array_task')}")
    lines.append(f"- **W 的尺度**：{info.get('W_scale')}；**H 的尺度**：{info.get('H_scale')}")
    lines.append(f"- **输出形状**：W {W.shape[0]} × {W.shape[1]}（基因 × 程序），H {H.shape[0]} × {H.shape[1]}（程序 × 细胞）")
    lines.append(f"- **使用度不全为零的细胞比例**：{frac_cells_nonzero:.3f}")
    for key in ("note", "factor_model", "theta", "chosen_restart", "final_delta_loglik", "n_groups", "groups", "n_factorize_workers"):
        if key in info:
            lines.append(f"- **{key}**：{info[key]}")

    # 每个程序按原始载荷排出的前 10 个基因（只是方便人工浏览；正式比较在分析阶段用统一的规则）
    lines.append("\n## 每个程序载荷最高的 10 个基因（原始载荷排序，仅供浏览）\n")
    for p in W.columns:
        top = W[p].sort_values(ascending=False).index[:10]
        lines.append(f"- {p}：{', '.join(top)}")

    (run_dir / "说明.md").write_text("\n".join(lines) + "\n")
    # 每个程序的使用度有多少来自单个来源（只是描述，不是评分）：H 按程序归一后，按来源求和取最大
    try:
        meta = pd.read_csv(inp / "cell_meta.tsv", sep="\t", index_col=0, usecols=["cell", "source", "major_v7"])
        Hn = H.to_numpy(float); Hn = Hn / np.maximum(Hn.sum(axis=1, keepdims=True), 1e-300)
        by_src = pd.DataFrame(Hn.T, index=meta.index).groupby(meta["source"].to_numpy()).sum()
        by_maj = pd.DataFrame(Hn.T, index=meta.index).groupby(meta["major_v7"].to_numpy()).sum()
        lines.append("\n## 每个程序的使用度分布（描述，不是评分）\n")
        lines.append("| 程序 | 使用度最多的来源 | 该来源占比 | 各 V7 大类占比 |")
        lines.append("|---|---|---|---|")
        for j, p in enumerate(H.index):
            top = by_src[j].idxmax()
            lines.append(f"| {p} | {top} | {by_src[j].max():.2f} | " + "，".join(f"{k} {v:.2f}" for k, v in by_maj[j].items()) + " |")
        by_src.columns = list(H.index); by_src.to_csv(run_dir / "usage_share_by_source.tsv", sep="\t", index_label="source", float_format="%.5g")
    except Exception as e:      # 描述失败不影响检查结果
        lines.append(f"\n（使用度分布未能生成：{e}）")
        (run_dir / "说明.md").write_text("\n".join(lines) + "\n")
    (run_dir / "说明.md").write_text("\n".join(lines) + "\n")
    (run_dir / "check.json").write_text(json.dumps({"problems": problems, "ok": not problems}, ensure_ascii=False))
    print(f"[说明] {run_dir / '说明.md'}；检查{'通过' if not problems else '未通过：' + '；'.join(problems)}")
    sys.exit(0 if not problems else 2)


if __name__ == "__main__":
    main()
