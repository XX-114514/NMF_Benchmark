#!/usr/bin/env python3
"""列出每个补充表的每个工作表：行列数、前 3 行、每列的非空条数（用来判断哪张表是程序基因表、有多少个程序、每个多少基因）。
用法: audit_signatures.py <签名目录> <输出目录>   （需要 openpyxl）"""
import sys, glob, os, zipfile, io, warnings
import pandas as pd
warnings.filterwarnings("ignore")
src, out = sys.argv[1], sys.argv[2]
txt = open(os.path.join(out, "signature_tables_detail.txt"), "w"); rows = []
def P(*a): print(*a, file=txt); txt.flush()
def do(name, fh):
    try: xl = pd.ExcelFile(fh, engine="openpyxl")
    except Exception as e: P("ERR", name, e); return
    for sh in xl.sheet_names:
        d = xl.parse(sh, header=None)
        P("=" * 100); P(f"{name} :: [{sh}] {d.shape[0]} x {d.shape[1]}")
        P(d.head(4).to_string(max_cols=14, max_colwidth=28))
        nn = d.notna().sum(0).tolist()
        P("  non-null per column (first 60):", nn[:60])
        rows.append(dict(file=name, sheet=sh, n_rows=d.shape[0], n_cols=d.shape[1], nonnull_min=min(nn) if nn else 0, nonnull_max=max(nn) if nn else 0,
                         first_row=" | ".join(str(x)[:22] for x in d.iloc[0].dropna().tolist()[:10]) if len(d) else ""))
for f in sorted(glob.glob(os.path.join(src, "*.xlsx"))): do(os.path.basename(f), f)
for f in sorted(glob.glob(os.path.join(src, "*.zip"))):
    z = zipfile.ZipFile(f)
    for n in z.namelist():
        if n.endswith(".xlsx"): do(os.path.basename(f) + "/" + n, io.BytesIO(z.read(n)))
pd.DataFrame(rows).to_csv(os.path.join(out, "signature_tables_sheets.tsv"), sep="\t", index=False)
print(len(rows), "sheets")
