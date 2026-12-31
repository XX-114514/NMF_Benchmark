"""
s03_explore_programs.py —— 试算：用"文献参照基因集 + 来源集中度 + 跨区室比对"解读已完成运行的程序（12-13，探索用，不是正式评分）

对每个已完成且检查通过的运行：
  1. 程序签名：W 每列 L1 归一后，score = 载荷 × 特异性（该基因在本程序的份额 / 在全部程序的份额之和），取前 50 个基因。
     （Claude 的选择：原始载荷前列被高丰度管家基因占据，见 12-09 的观察；特异性单独用又会挑出低表达噪声基因。）
  2. 与参照基因集（analysis/s02_reference_sets.py 的 T/B 整理集合 + MSigDB Hallmark）做超几何检验，背景 = 该场景 4000 个 HVG。
     判为"命中"：p < 1e-6 且重叠 ≥ 4 个基因（Claude 定的阈值，未校准）。每个程序取 p 最小的整理集合作为标签。
  3. 来源集中度：usage_share_by_source.tsv 里的最大来源份额，除以该来源的细胞份额（>3 视为来源集中，Claude 定），
     以及有效来源数 = exp(份额的熵)。
  4. 跨区室比对：同一方法、K、种子下，T/NK 程序与 B/浆细胞程序在共有 HVG 上的 score 余弦，≥ 0.5 记为"共享程序"。
输出 reports/explore_truth/：program_annotation.tsv、detection_by_method.tsv、cross_compartment_pairs.tsv、SUMMARY.md
用法：python -I analysis/s03_explore_programs.py
"""
import sys, json, math, collections
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import hypergeom

ROOT = Path("<NMFBENCH_ROOT>/tb_atlas")
sys.path.insert(0, str(ROOT / "analysis"))
from s02_reference_sets import sets_for

OUT = ROOT / "reports/explore_truth"; OUT.mkdir(parents=True, exist_ok=True)
HALLMARK = Path("<NMFBENCH_ROOT>/data/priors/msigdb_hallmark_human_2025.1.tsv")
TOP = 50; P_HIT = 1e-6; MIN_OV = 4; SRC_ENRICH = 3.0; COS_SHARED = 0.5
SCEN = {"tnk_atlas": "tnk", "bplasma_atlas": "b", "tnk_atlas_g30": "tnk", "bplasma_atlas_g30": "b"}

hall = pd.read_csv(HALLMARK, sep="\t").groupby("gs_name")["gene_symbol"].apply(set).to_dict()


def program_scores(W):
    Wn = W / W.sum(axis=0).replace(0, np.nan)
    spec = Wn.div(Wn.sum(axis=1).replace(0, np.nan), axis=0)
    return (Wn * spec).fillna(0.0)


def enrich(top, sets, universe):
    N, n = len(universe), len(top)
    res = {}
    for name, genes in sets.items():
        g = set(genes) & universe
        if len(g) < 4:
            continue
        ov = len(top & g)
        res[name] = (hypergeom.sf(ov - 1, N, len(g), n) if ov else 1.0, ov, len(g))
    return res


rows, scores_keep = [], {}
for sc, comp in SCEN.items():
    base = ROOT / "data/inputs" / sc
    if not base.exists():
        continue
    universe = set((base / "genes.txt").read_text().split())
    ref = sets_for(comp)
    cur = {k: v[2] for k, v in ref.items()}
    hal = {k: v for k, v in hall.items() if 10 <= len(v & universe)}
    ps = pd.read_csv(base / "per_source.tsv", sep="\t").set_index("source")
    cell_share = ps["n_cells_in_input"] / ps["n_cells_in_input"].sum()
    for d in sorted((ROOT / "runs" / sc).glob("*/K*_s*")):
        chk = d / "check.json"
        if not chk.exists() or not json.loads(chk.read_text()).get("ok"):
            continue
        method = d.parent.name; K = int(d.name.split("_")[0][1:]); seed = int(d.name.split("_s")[1])
        W = pd.read_csv(d / "W.tsv.gz", sep="\t", index_col=0)
        S = program_scores(W)
        scores_keep[(sc, method, K, seed)] = S
        us = pd.read_csv(d / "usage_share_by_source.tsv", sep="\t", index_col=0) if (d / "usage_share_by_source.tsv").exists() else None
        for p in S.columns:
            top = set(S[p].nlargest(TOP).index)
            e = enrich(top, cur, universe)
            hits = {k: v for k, v in e.items() if v[0] < P_HIT and v[1] >= MIN_OV}
            best = min(hits, key=lambda k: hits[k][0]) if hits else ""
            eh = enrich(top, hal, universe)
            hh = {k: v for k, v in eh.items() if v[0] < P_HIT and v[1] >= MIN_OV}
            besth = min(hh, key=lambda k: hh[k][0]) if hh else ""
            r = dict(scenario=sc, method=method, K=K, seed=seed, program=p,
                     label=best, label_class=ref[best][0] if best else "unlabelled",
                     label_p=hits[best][0] if best else np.nan, label_overlap=hits[best][1] if best else 0,
                     all_hits=";".join(f"{k}({v[1]})" for k, v in sorted(hits.items(), key=lambda kv: kv[1][0])),
                     hallmark=besth, hallmark_overlap=hh[besth][1] if besth else 0,
                     top15=",".join(S[p].nlargest(15).index))
            if us is not None and p in us.columns:
                sh = us[p].clip(lower=0); sh = sh / sh.sum() if sh.sum() > 0 else sh
                top_src = sh.idxmax()
                r.update(top_source=top_src, top_source_share=round(float(sh.max()), 4),
                         top_source_enrichment=round(float(sh.max() / cell_share.get(top_src, np.nan)), 2),
                         eff_sources=round(float(math.exp(-(sh[sh > 0] * np.log(sh[sh > 0])).sum())), 2))
            rows.append(r)
    print(f"[{sc}] 读完，累计 {len(rows)} 个程序", flush=True)

A = pd.DataFrame(rows)
A["source_concentrated"] = A["top_source_enrichment"] > SRC_ENRICH
A.to_csv(OUT / "program_annotation.tsv", sep="\t", index=False)

# 检出矩阵：每个场景 × 方法 × 参照集合，有多少比例的运行里至少一个程序命中它（用 all_hits，不只看最佳标签）
det = []
for (sc, m), g in A.groupby(["scenario", "method"]):
    runs = g.groupby(["K", "seed"])
    nrun = runs.ngroups
    names = collections.Counter()
    firstK = {}
    for (K, seed), gg in runs:
        hit = set()
        for s in gg["all_hits"].dropna():
            hit |= {x.split("(")[0] for x in s.split(";") if x}
        for h in hit:
            names[h] += 1
            firstK[h] = min(firstK.get(h, 99), K)
    for h, c in names.items():
        det.append(dict(scenario=sc, method=m, ref_set=h, runs_detected=c, runs_total=nrun,
                        frac=round(c / nrun, 2), smallest_K=firstK[h]))
D = pd.DataFrame(det)
D.to_csv(OUT / "detection_by_method.tsv", sep="\t", index=False)

# 跨区室：同一方法 / K / 种子，T/NK 与 B 程序的 score 余弦
pairs = []
lab = A.set_index(["scenario", "method", "K", "seed", "program"])["label"].to_dict()
for (sc, m, K, s), St in scores_keep.items():
    if SCEN[sc] != "tnk":
        continue
    sb = sc.replace("tnk_atlas", "bplasma_atlas")
    Sb = scores_keep.get((sb, m, K, s))
    if Sb is None:
        continue
    g = St.index.intersection(Sb.index)
    a = St.loc[g].values; b = Sb.loc[g].values
    a = a / np.linalg.norm(a, axis=0, keepdims=True).clip(1e-12); b = b / np.linalg.norm(b, axis=0, keepdims=True).clip(1e-12)
    C = a.T @ b
    for i, j in zip(*np.where(C >= COS_SHARED)):
        pairs.append(dict(scenario_pair=f"{sc}|{sb}", method=m, K=K, seed=s, tnk_program=St.columns[i], b_program=Sb.columns[j],
                          cosine=round(float(C[i, j]), 3), tnk_label=lab.get((sc, m, K, s, St.columns[i]), ""),
                          b_label=lab.get((sb, m, K, s, Sb.columns[j]), "")))
P = pd.DataFrame(pairs)
P.to_csv(OUT / "cross_compartment_pairs.tsv", sep="\t", index=False)

# ---------- 摘要 ----------
md = ["# 程序解读试算（s03_explore_programs.py）", "",
      "探索用，不是正式评分。阈值都是 Claude 定的，未校准：前 50 个基因；超几何 p < 1e-6 且重叠 ≥ 4；来源富集 > 3；跨区室余弦 ≥ 0.5。", ""]
for sc in A["scenario"].unique():
    g = A[A.scenario == sc]
    md += [f"## {sc}", "", f"{g.groupby(['method','K','seed']).ngroups} 个运行，{len(g)} 个程序。", "",
           "### 程序类别（按最佳标签）", "", "| 类别 | 程序数 | 占比 | 其中来源集中 |", "|---|---|---|---|"]
    for c, gg in g.groupby("label_class"):
        md.append(f"| {c} | {len(gg)} | {len(gg)/len(g):.1%} | {gg['source_concentrated'].mean():.1%} |")
    md += ["", "### 标签出现次数（最佳标签）", "", "| 标签 | 程序数 | 涉及方法数 |", "|---|---|---|"]
    for l, gg in g[g.label != ""].groupby("label"):
        md.append(f"| {l} | {len(gg)} | {gg['method'].nunique()} |")
    d = D[D.scenario == sc].pivot_table(index="ref_set", columns="method", values="frac", fill_value=0)
    md += ["", "### 检出率：每个方法的运行里，至少一个程序命中该集合的比例", "", d.round(2).to_markdown(), ""]
if len(P):
    md += ["## 跨区室共享程序（余弦 ≥ 0.5）", "",
           P.assign(pair=P.tnk_label.replace("", "未标注") + " ↔ " + P.b_label.replace("", "未标注"))
            .groupby("pair").agg(n=("cosine", "size"), methods=("method", "nunique"), median_cos=("cosine", "median"))
            .sort_values("n", ascending=False).head(25).to_markdown(), ""]
(OUT / "SUMMARY.md").write_text("\n".join(md))
print("[完成]", OUT)
