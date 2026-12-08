#!/usr/bin/env python3
"""核查 3CA 的 tar.gz（不解压到磁盘）：每个子数据集的矩阵类型与维度、细胞注释字段、恶性细胞数、样本数。
用法: audit_3ca.py <tar 目录> <输出目录>"""
import sys, glob, os, tarfile, io, csv, collections
src, out = sys.argv[1], sys.argv[2]; os.makedirs(out, exist_ok=True)
txt = open(os.path.join(out, "3ca_detail.txt"), "w"); rows = []
def P(*a): print(*a, file=txt); txt.flush()
for f in sorted(glob.glob(os.path.join(src, "Data_*.tar.gz"))):
    name = os.path.basename(f)[5:-7]; sub = collections.defaultdict(dict)
    P("=" * 100); P(name)
    with tarfile.open(f, "r|gz") as tf:
        for m in tf:
            if not m.isfile(): continue
            d, b = os.path.split(m.name); d = d.split("/", 1)[1] if "/" in d else "."
            P(f"  {m.size:>13,d}  {m.name}")
            if b.endswith(".mtx"):
                fh = tf.extractfile(m); hdr = fh.readline().decode().strip(); line = fh.readline().decode()
                while line.startswith("%"): line = fh.readline().decode()
                dims = line.split(); vals = [fh.readline().decode().split()[-1] for _ in range(5000)]
                vals = [float(v) for v in vals if v]
                sub[d].setdefault("mtx", []).append(dict(file=b, header=hdr.split()[-2], rows=int(dims[0]), cols=int(dims[1]), nnz=int(dims[2]),
                    integer=all(v == round(v) for v in vals), vmax=max(vals)))
            elif b == "Cells.csv":
                r = list(csv.DictReader(io.StringIO(tf.extractfile(m).read().decode("utf8", "replace")))); sub[d]["cells"] = r
            elif b in ("Genes.txt", "Samples.csv"):
                sub[d][b] = sum(1 for _ in tf.extractfile(m))
            elif b.lower().endswith((".csv", ".txt", ".xlsx", ".rds")) :
                sub[d].setdefault("other", []).append(b)
    top_samples = sub.get(".", {}).get("Samples.csv")
    for d, s in sorted(sub.items()):
        if "cells" not in s and "mtx" not in s: continue
        c = s.get("cells", []); cols = list(c[0].keys()) if c else []
        ct = collections.Counter(x.get("cell_type", "NA") or "NA" for x in c)
        mal = [x for x in c if (x.get("cell_type", "") or "").lower().startswith("malignan")]
        sm = collections.Counter(x.get("sample", "NA") for x in mal)
        allsm = set(x.get("sample", "NA") for x in c)
        for mt in s.get("mtx", [dict(file="", header="", rows=0, cols=0, nnz=0, integer="", vmax="")]):
            rows.append(dict(dataset=name, subset=d, matrix=mt["file"], mtx_field=mt["header"], n_genes=mt["rows"], n_cells_matrix=mt["cols"],
                values_integer=mt["integer"], value_max_first5000=mt["vmax"], n_cells_annot=len(c), n_samples=len(allsm),
                has_cell_type="cell_type" in cols, n_malignant=len(mal), n_samples_with_malignant=len(sm),
                n_samples_malignant_ge50=sum(v >= 50 for v in sm.values()), n_samples_malignant_ge200=sum(v >= 200 for v in sm.values()),
                median_malignant_per_sample=(sorted(sm.values())[len(sm)//2] if sm else 0),
                has_cna="|".join(k for k in cols if "cna" in k.lower() or "clone" in k.lower()), cell_columns="|".join(cols)))
        P(f"  [{d}] cells {len(c)} | columns {cols}"); P(f"  [{d}] cell_type: {dict(ct.most_common(14))}")
        for k in cols:
            if k in ("", "cell_name", "sample", "cell_type") : continue
            v = collections.Counter(x[k] for x in c)
            if len(v) <= 40: P(f"  [{d}] {k}: {dict(v.most_common(12))}")
        P(f"  [{d}] malignant per sample: {dict(sm.most_common())}")
    print(name, "done", flush=True)
w = csv.DictWriter(open(os.path.join(out, "3ca_summary.tsv"), "w"), fieldnames=list(rows[0].keys()), delimiter="\t"); w.writeheader(); w.writerows(rows)
