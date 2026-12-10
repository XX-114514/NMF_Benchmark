#!/usr/bin/env python3
"""核查 Cook 2020 (GSE147405) 和 scmixology 的 tar：每个子实验的细胞数、基因数、是否整数计数、时间点/处理/混合比例。
用法: audit_cook_scmix.py <cook tar> <scmixology tar> <输出目录>"""
import sys, tarfile, io, gzip, os
import pandas as pd, numpy as np
cook, scmix, out = sys.argv[1:4]
txt = open(os.path.join(out, "cook_scmix_detail.txt"), "w")
def P(*a): print(*a, file=txt); txt.flush()
rows = []; meta = {}; mats = {}
with tarfile.open(cook) as tf:
    for m in tf:
        b = os.path.basename(m.name)
        if b.endswith("_metadata.csv.gz"):
            meta[b.replace("GSE147405_", "").replace("_metadata.csv.gz", "")] = pd.read_csv(io.BytesIO(tf.extractfile(m).read()), compression="gzip", index_col=0)
        elif b.endswith("_UMI_matrix.csv.gz"):
            d = pd.read_csv(io.BytesIO(tf.extractfile(m).read()), compression="gzip", index_col=0)
            v = d.values; mats[b.replace("GSE147405_", "").replace("_UMI_matrix.csv.gz", "")] = dict(shape=d.shape, integer=bool(np.all(v == np.round(v))), genes_first=str(d.index[0]).isalpha() or True,
                 med_total=float(np.median(v.sum(0))), med_total_row=float(np.median(v.sum(1))), idx0=list(map(str, d.index[:3])), col0=list(map(str, d.columns[:2])))
for k in sorted(mats):
    md = meta.get(k); mt = mats[k]; P("=" * 90); P(k, mt)
    r = dict(experiment=k, matrix_shape=f"{mt['shape'][0]}x{mt['shape'][1]}", integer=mt["integer"], n_cells_meta=len(md) if md is not None else 0)
    if md is not None:
        P("  meta cols:", list(md.columns))
        for c in md.columns:
            if md[c].dtype.kind in "fiu" and md[c].nunique() > 20: continue
            vc = md[c].astype(str).value_counts(); 
            if len(vc) <= 30: P(f"  {c}: {dict(vc)}")
        for c in ("Time", "Drug", "Treatment", "CellLine"):
            if c in md: r[c] = ";".join(f"{a}:{b}" for a, b in md[c].astype(str).value_counts().sort_index().items())[:300]
    rows.append(r)
pd.DataFrame(rows).to_csv(os.path.join(out, "cook2020_summary.tsv"), sep="\t", index=False)
print(pd.DataFrame(rows).to_string(max_colwidth=120))
rows = []
with tarfile.open(scmix) as tf:
    files = {os.path.basename(m.name): m for m in tf if m.name.endswith(".csv.gz")}
    for b in sorted(files):
        if not b.endswith(".count.csv.gz"): continue
        k = b.replace(".count.csv.gz", "")
        d = pd.read_csv(io.BytesIO(tf.extractfile(files[b]).read()), compression="gzip", index_col=0)
        md = pd.read_csv(io.BytesIO(tf.extractfile(files[k + ".metadata.csv.gz"]).read()), compression="gzip", index_col=0)
        v = d.values; P("=" * 90); P(k, d.shape, "integer", bool(np.all(v == np.round(v))), "meta cols:", list(md.columns))
        r = dict(dataset=k, n_genes=d.shape[0], n_cells=d.shape[1], integer=bool(np.all(v == np.round(v))), median_total=float(np.median(v.sum(0))), n_cells_meta=len(md))
        for c in md.columns:
            if md[c].dtype.kind in "fiu" and md[c].nunique() > 20: continue
            vc = md[c].astype(str).value_counts()
            if len(vc) <= 40: P(f"  {c}: {dict(vc)}")
        pc = [c for c in md.columns if c in ("H2228_prop", "H1975_prop", "HCC827_prop", "H2228", "H1975", "HCC827")]
        if pc:
            combo = md[pc].astype(str).agg("/".join, axis=1).value_counts(); r["n_mixture_combos"] = len(combo); r["mix_cols"] = "|".join(pc)
            P("  mixture combos:", dict(combo))
        if "cell_line" in md: r["cell_lines"] = ";".join(f"{a}:{b}" for a, b in md["cell_line"].value_counts().items())
        if "mRNA_amount" in md: r["mRNA_amount"] = ";".join(f"{a}:{b}" for a, b in md["mRNA_amount"].value_counts().items())
        rows.append(r)
pd.DataFrame(rows).to_csv(os.path.join(out, "scmixology_summary.tsv"), sep="\t", index=False)
print(pd.DataFrame(rows).to_string(max_colwidth=90))
