#!/usr/bin/env python3
"""核查 scPerturb 的 h5ad：维度、X 是否为整数计数、对照细胞数、扰动/细胞系/剂量/时间的构成。
用法: audit_h5ad.py <h5ad 目录> <输出目录>"""
import sys, glob, os, json, warnings
import numpy as np, pandas as pd, anndata as ad
warnings.filterwarnings("ignore")
src, out = sys.argv[1], sys.argv[2]; os.makedirs(out, exist_ok=True)
rows = []; txt = open(os.path.join(out, "h5ad_detail.txt"), "w")
def P(*a):
    print(*a, file=txt); txt.flush()
for f in sorted(glob.glob(os.path.join(src, "*.h5ad"))):
    a = ad.read_h5ad(f, backed="r"); n, g = a.shape; name = os.path.basename(f)
    rng = np.random.default_rng(0); idx = np.sort(rng.choice(n, size=min(3000, n), replace=False))
    X = a.X[idx]; X = X.toarray() if hasattr(X, "toarray") else np.asarray(X)
    is_int = bool(np.all(X == np.round(X))); umi = np.median(X.sum(1)); ng = np.median((X > 0).sum(1))
    o = a.obs
    P("=" * 100); P(name, a.shape, "| integer:", is_int, "| X max:", float(X.max()), "| median total:", float(umi), "| median genes:", float(ng))
    P("layers:", list(a.layers.keys()), "| raw:", a.raw is not None, "| var cols:", list(a.var.columns)[:8])
    P("obs cols:", list(o.columns))
    for c in o.columns:
        if o[c].dtype.kind in "fiu" and c not in ("dose_value", "dose_value_2", "nperts", "time"): continue
        v = o[c].astype(str).value_counts(dropna=False)
        if len(v) > 0.5 * n: continue
        P(f"  {c}: {len(v)} levels | " + "; ".join(f"{k}={x}" for k, x in v.head(15).items()))
    pert = o["perturbation"].astype(str) if "perturbation" in o else pd.Series(["NA"] * n)
    ctrl = int(pert.str.lower().isin(["control", "ctrl", "nan", "non-targeting"]).sum())
    r = dict(file=name, n_cells=n, n_genes=g, X_integer=is_int, median_total=float(umi), median_genes=float(ng),
             n_perturbations=int(pert.nunique()), n_control_cells=ctrl,
             perturbation_type=";".join(sorted(o["perturbation_type"].astype(str).unique())) if "perturbation_type" in o else "",
             n_cell_lines=int(o["cell_line"].astype(str).nunique()) if "cell_line" in o else 0,
             cell_lines=";".join(sorted(o["cell_line"].astype(str).unique())[:6]) if "cell_line" in o else "",
             n_doses=int(o["dose_value"].astype(str).nunique()) if "dose_value" in o else 0,
             n_timepoints=int(o["time"].astype(str).nunique()) if "time" in o else 0,
             nperts_levels=";".join(f"{k}:{x}" for k, x in o["nperts"].astype(str).value_counts().items()) if "nperts" in o else "",
             cancer=";".join(sorted(o["cancer"].astype(str).unique())) if "cancer" in o else "")
    rows.append(r)
    for a_, b_ in (("cell_line", "perturbation"), ("perturbation", "dose_value"), ("perturbation", "time")):
        if a_ in o and b_ in o and o[a_].nunique() <= 12 and o[b_].nunique() <= 20:
            P(f"  crosstab {a_} x {b_}:"); P(pd.crosstab(o[a_].astype(str), o[b_].astype(str)).to_string())
pd.DataFrame(rows).to_csv(os.path.join(out, "h5ad_summary.tsv"), sep="\t", index=False)
print(pd.DataFrame(rows).to_string())
