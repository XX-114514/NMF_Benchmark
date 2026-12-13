"""
s01_run_status.py —— 汇总运行情况（不打分）

对任务表里的每一行，查它的运行目录和 Slurm 记录，给出状态：
  完成且检查通过 / 完成但检查有问题 / 运行中 / 排队中 / 失败（超时、内存不足、报错）/ 未提交
分母永远是任务表里计划的任务数，失败和没跑完的都算在里面。

输出 reports/run_status/
  runs_long.tsv            每个任务一行：状态、是否收敛、迭代数、拟合耗时、总耗时、峰值内存、Slurm 状态和 MaxRSS、节点
  by_method.tsv            场景 × 方法：计划数、各状态数、收敛数、耗时中位数和最大值、峰值内存最大值
  by_method_k.tsv          场景 × 方法 × K 的耗时和内存（种子取中位数）
  programs_top_genes.tsv   每个已完成运行的每个程序：原始载荷最高的 20 个基因、使用度最多的来源及占比、
                           该来源的细胞占比、各 V7 大类的使用度占比
  SUMMARY.md               以上内容的可读汇总

用法：bash analysis/run_status.sh [任务表名 ...]   （先在宿主机导出 sacct，再在镜像里运行本脚本）
      python -I s01_run_status.py [任务表名 ...]   （默认全部 7 张表）
"""
import sys, json, subprocess, pathlib, time, collections

import numpy as np
import pandas as pd

ROOT = pathlib.Path("<NMFBENCH_ROOT>/tb_atlas")
OUT = ROOT / "reports/run_status"
TABLES = sys.argv[1:] or (["quick_tnk", "slow_tnk", "cnmf_tnk", "quick_b", "slow_b", "cnmf_b", "long_b", "long_tnk"]
          + [f"{t}_{c}_g30" for c in ("tnk", "b") for t in ("quick", "slow", "ft", "schpf", "cnmf", "long")]
          + [f"{t}_{c}_dev" for c in ("tnk", "b") for t in ("quick", "slow", "ft", "schpf", "cnmf", "long")]
          + [f"{t}_{c}_g30s" for c in ("tnk", "b") for t in ("quick", "slow", "ft", "schpf", "cnmf", "long")])


def slurm_states():
    """读 logs/submitted_jobs.txt 里的作业号，用 sacct 查每个数组任务的状态。返回 {(任务表, 行号): dict}，同一任务取最新的作业。"""
    jobs = []
    for line in (ROOT / "logs/submitted_jobs.txt").read_text().splitlines():
        p = line.split()
        if len(p) >= 5 and p[3] == "作业" and p[2] in TABLES and "已取消" not in line:
            jobs.append((p[2], p[4]))
    res = {}
    for table, jid in jobs:
        f = OUT / "sacct" / f"{jid}.txt"      # 由 run_status.sh 在宿主机上用 sacct 导出（镜像里没有 sacct）
        out = f.read_text() if f.exists() else ""
        main, rss = {}, collections.defaultdict(float)
        for l in out.splitlines():
            jidf, state, elapsed, maxrss, node, exitc = l.split("|")
            if "_" not in jidf:
                continue
            arr = jidf.split("_")[1]
            if "." in arr:                                   # .batch / .extern 步骤：只取 MaxRSS
                a = arr.split(".")[0]
                if maxrss:
                    v = float(maxrss.rstrip("KMG")) * {"K": 1 / 1024, "M": 1, "G": 1024}.get(maxrss[-1], 1 / 1048576)
                    rss[a] = max(rss[a], v)
            elif arr.isdigit():
                main[arr] = dict(slurm_job=f"{jid}_{arr}", slurm_state=state.split()[0], slurm_elapsed=elapsed, node=node, exit_code=exitc)
            elif arr.startswith("["):                        # 还没开始的任务，如 [5-20%10]
                rng = arr.strip("[]").split("%")[0]
                for part in rng.split(","):
                    a, _, b = part.partition("-")
                    for i in range(int(a), int(b or a) + 1):
                        main[str(i)] = dict(slurm_job=f"{jid}_{i}", slurm_state="PENDING", slurm_elapsed="", node="", exit_code="")
        for a, d in main.items():
            d["slurm_maxrss_mb"] = round(rss[a], 1) if a in rss else np.nan
            res[(table, int(a))] = d
    return res


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    sl = slurm_states()
    rows, progs = [], []
    meta_cache = {}
    for table in TABLES:
        tasks = pd.read_csv(ROOT / "tasks" / f"{table}.tsv", sep="\t")
        for _, t in tasks.iterrows():
            d = ROOT / "runs" / t.scenario / t.method / f"K{t.K}_s{t.seed}"
            r = dict(table=table, task=int(t.task), scenario=t.scenario, method=t.method, K=int(t.K), seed=int(t.seed))
            r.update(sl.get((table, int(t.task)), dict(slurm_state="NOT_SUBMITTED")))
            info = json.loads((d / "run_info.json").read_text()) if (d / "run_info.json").exists() else {}
            chk = json.loads((d / "check.json").read_text()) if (d / "check.json").exists() else None
            if chk is not None:
                r["status"] = "完成" if chk["ok"] else "完成但检查有问题"
                r["problems"] = "；".join(chk["problems"])
            elif r["slurm_state"] == "RUNNING":
                r["status"] = "运行中"
            elif r["slurm_state"] == "PENDING":
                r["status"] = "排队中"
            elif r["slurm_state"] == "NOT_SUBMITTED":
                r["status"] = "未提交"
            else:
                r["status"] = "失败：" + r["slurm_state"]
            for k in ("converged", "n_iter", "seconds", "peak_rss_mb", "objective", "package", "host", "threads", "n_cells", "finished"):
                r[k] = info.get(k)
            wt = d / "wall_seconds_total.txt"
            r["wall_seconds_total"] = float(wt.read_text()) if wt.exists() else np.nan
            rows.append(r)
            # 每个程序的基因和使用度分布（只读小文件：W 和 usage_share_by_source.tsv）
            if chk is not None and (d / "usage_share_by_source.tsv").exists():
                if t.scenario not in meta_cache:
                    ps = pd.read_csv(ROOT / "data/inputs" / t.scenario / "per_source.tsv", sep="\t").set_index("source")
                    meta_cache[t.scenario] = ps["n_cells_in_input"] / ps["n_cells_in_input"].sum()
                share = meta_cache[t.scenario]
                W = pd.read_csv(d / "W.tsv.gz", sep="\t", index_col=0)
                U = pd.read_csv(d / "usage_share_by_source.tsv", sep="\t", index_col=0)
                for p in W.columns:
                    top = U[p].idxmax()
                    progs.append(dict(scenario=t.scenario, method=t.method, K=int(t.K), seed=int(t.seed), program=p,
                                      top_source=top, top_source_usage_share=round(float(U[p].max()), 4),
                                      top_source_cell_share=round(float(share[top]), 4),
                                      n_sources_for_half_usage=int((U[p].sort_values(ascending=False).cumsum() < 0.5).sum() + 1),
                                      top20_genes_raw_loading=",".join(W[p].sort_values(ascending=False).index[:20])))
    L = pd.DataFrame(rows)
    for c in ("slurm_maxrss_mb", "seconds", "peak_rss_mb", "n_iter", "wall_seconds_total"):      # 还没有任何记录时这些列可能不存在或不是数值
        L[c] = pd.to_numeric(L[c], errors="coerce") if c in L else np.nan
    L.to_csv(OUT / "runs_long.tsv", sep="\t", index=False)
    P = pd.DataFrame(progs)
    P.to_csv(OUT / "programs_top_genes.tsv", sep="\t", index=False)

    done = L[L.status.str.startswith("完成")]
    g = L.groupby(["scenario", "method"], sort=False)
    B = g.agg(planned=("task", "size"),
              done_ok=("status", lambda s: (s == "完成").sum()),
              done_with_problems=("status", lambda s: (s == "完成但检查有问题").sum()),
              running=("status", lambda s: (s == "运行中").sum()),
              pending=("status", lambda s: (s == "排队中").sum()),
              failed=("status", lambda s: s.str.startswith("失败").sum()),
              failed_states=("status", lambda s: ",".join(sorted(set(x.split("：")[1] for x in s if x.startswith("失败"))))),
              ).reset_index()
    d2 = done.groupby(["scenario", "method"]).agg(
        converged_true=("converged", lambda s: (s == True).sum()), converged_false=("converged", lambda s: (s == False).sum()),
        fit_seconds_median=("seconds", "median"), fit_seconds_max=("seconds", "max"),
        wall_seconds_median=("wall_seconds_total", "median"), peak_rss_mb_max=("peak_rss_mb", "max"),
        slurm_maxrss_mb_max=("slurm_maxrss_mb", "max")).reset_index()
    B = B.merge(d2, on=["scenario", "method"], how="left")
    B.to_csv(OUT / "by_method.tsv", sep="\t", index=False)
    BK = done.groupby(["scenario", "method", "K"]).agg(n=("task", "size"), fit_seconds=("seconds", "median"), n_iter=("n_iter", "median"),
                                                       converged=("converged", lambda s: f"{(s == True).sum()}/{len(s)}" if s.notna().any() else "不适用"),
                                                       peak_rss_mb=("peak_rss_mb", "max")).reset_index()
    BK.to_csv(OUT / "by_method_k.tsv", sep="\t", index=False)

    fmt = lambda x: "" if pd.isna(x) else (f"{x / 3600:.1f} 小时" if x >= 3600 else f"{x / 60:.1f} 分钟" if x >= 60 else f"{x:.0f} 秒")
    md = [f"# 运行情况汇总（{time.strftime('%Y-%m-%d %H:%M')}）\n",
          "不打分。分母是任务表里计划的任务数。耗时是单次运行的拟合时间（cNMF 为 8 个进程并行的墙钟时间，其余单线程）。\n",
          f"任务表：{', '.join(TABLES)}；共 {len(L)} 个任务：" + "，".join(f"{k} {v}" for k, v in L.status.value_counts().items()) + "\n"]
    for sc, sub in B.groupby("scenario", sort=False):
        md += [f"\n## {sc}\n", "| 方法 | 计划 | 完成 | 检查有问题 | 运行中 | 排队 | 失败 | 收敛 / 未收敛 | 拟合耗时 中位数 | 最长 | 峰值内存 |", "|---|---|---|---|---|---|---|---|---|---|---|"]
        for _, r in sub.iterrows():
            conv = "" if pd.isna(r.converged_true) else f"{int(r.converged_true)} / {int(r.converged_false)}"
            mem = "" if pd.isna(r.peak_rss_mb_max) else f"{r.peak_rss_mb_max / 1024:.1f} GB"
            md.append(f"| {r.method} | {r.planned} | {r.done_ok} | {r.done_with_problems} | {r.running} | {r.pending} | "
                      f"{r.failed}{'（' + r.failed_states + '）' if r.failed else ''} | {conv} | {fmt(r.fit_seconds_median)} | {fmt(r.fit_seconds_max)} | {mem} |")
    if len(P):
        md.append("\n## 程序的来源集中度（描述，不是评分）\n")
        md.append("对每个程序：使用度最多的那个来源占该程序总使用度的比例，除以这个来源的细胞占比。比值远大于 1 表示这个程序集中在一个来源。\n")
        P["enrich"] = P.top_source_usage_share / P.top_source_cell_share
        md += ["| 场景 | 方法 | 程序数 | 最大来源占比 > 0.5 的程序比例 | 富集比中位数 | 富集比 > 3 的程序比例 |", "|---|---|---|---|---|---|"]
        for (sc, m), s in P.groupby(["scenario", "method"], sort=False):
            md.append(f"| {sc} | {m} | {len(s)} | {(s.top_source_usage_share > 0.5).mean():.2f} | {s.enrich.median():.2f} | {(s.enrich > 3).mean():.2f} |")
    (OUT / "SUMMARY.md").write_text("\n".join(md) + "\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
