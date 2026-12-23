"""
t02_build_truth.py —— 6 个文献签名场景的真值签名，整理成 CanSig 的格式（每个状态一列基因，按重要性排序）  2026-12-23

用户 12-23："先打分，输出任务1和2的正式结果"。下面的取舍都是 Claude 定的，未经用户逐项确认：
  1. 不含细胞周期签名：进入 NMF 和打分的只有 G1 细胞，与 CanSig 对 GBM 的做法一致。
  2. 每个签名最多用前 50 个基因（CanSig 的 score_signature 自己截断），原表的顺序即重要性顺序（已检查，不是字母序）。
  3. Filbin 用 AC、OC、OPC 三个；OPC 只有 19 个基因；OPC_variable 与 OPC 是同一谱系，不用。
  4. van Galen 用"肿瘤来源、逐细胞类型"的 6 个；GMP-like 那一列在原表里写着"见合并签名"，所以取合并表里的 GMP-like。
  5. Gojo 的签名按部位分别得到，分成两个签名集：后颅窝 7 个（gojo_pf）、幕上 8 个（gojo_st），各去掉 S 期和 G2M 期。
     每个签名集只在该部位的肿瘤细胞上打分（部位以原文 Table S2 的细胞注释为准）；NMF 仍是在全部肿瘤上跑的那一次。
     脊髓（SP）只有 1 个患者（MUV068），不评。
输出：data/truth/annotations/<签名集>.csv、data/truth/truth_overview.tsv；打分用的细胞子集 data/inputs/gojo_{pf,st}/、data/preprocessed/gojo_{pf,st}.h5ad（链接）
"""
import io, zipfile
from pathlib import Path
import numpy as np, pandas as pd, openpyxl, anndata as ad

E = Path("<NMFBENCH_ROOT>/ext_pilot"); S = E.parent / "data/external/literature_g4/signatures"
OUT = E / "data/truth/annotations"
L = pd.read_csv(E / "data/truth/source/scalop_long.tsv", sep="\t")
sca = lambda n: L[L.signature == n].sort_values("rank").gene.tolist()
rows = lambda wb, s: list(wb[s].iter_rows(values_only=True))
clean = lambda v: [str(x).strip() for x in v if x is not None and str(x).strip()]

T = {}
T["venteicher_3"] = ("venteicher_astrocytoma", {"AC": sca("IDH_A_AC"), "OC": sca("IDH_A_OC"), "Stemness": sca("IDH_A_Stemness")})
T["tirosh_3"] = ("tirosh_oligodendroglioma", {"AC": sca("IDH_O_AC"), "OC": sca("IDH_O_OC"), "Stemness": sca("IDH_O_Stemness")})
T["filbin_3"] = ("filbin_h3k27m", {"AC": sca("H3_K27M_AC"), "OC": sca("H3_K27M_OC"), "OPC": sca("H3_K27M_OPC")})

R = rows(openpyxl.load_workbook(S / "raghavan2021_Cell_mmc3.xlsx"), "S3 sc gene scores (30 genes)")
h = next(i for i, r in enumerate(R) if "scBasal" in r)
T["raghavan_3"] = ("raghavan_pdac", {n: clean([r[R[h].index(n)] for r in R[h + 1:h + 31]]) for n in ("scBasal", "scClassical", "IC")})

wb = openpyxl.load_workbook(S / "vangalen2019_Cell_mmc3.xlsx"); R = [r for r in rows(wb, wb.sheetnames[0])]
h = next(i for i, r in enumerate(R) if r[0] == "#"); body = [r for r in R[h + 1:] if isinstance(r[0], (int, float))]
assert R[h][5] == "GMP-like" and list(R[h][7:13]) == ["HSC-like", "Progenitor-like", "GMP-like", "Promono-like", "Monocyte-like", "cDC-like"]
T["vangalen_6"] = ("vangalen_aml", {n: clean([r[c] for r in body]) for n, c in
                                    (("HSC-like", 7), ("Progenitor-like", 8), ("GMP-like", 5), ("Promono-like", 10), ("Monocyte-like", 11), ("cDC-like", 12))})

z = zipfile.ZipFile(S / "gojo2020_CancerCell_PMC7479515_supp.zip")
wb = openpyxl.load_workbook(io.BytesIO(z.read("mmc3.xlsx")))
smp = pd.read_csv(E / "data/inputs/gojo_ependymoma/cell_meta.tsv", sep="\t", index_col=0)
site = {}
for name, sh in (("gojo_pf", "PF-EPN"), ("gojo_st", "ST-EPN")):
    R = rows(wb, sh); hd = R[1]
    T[f"{name}{7 if name == 'gojo_pf' else 8}"] = (name, {n: clean([r[j] for r in R[2:]]) for j, n in enumerate(hd) if n and "Phase" not in n})
    site[name] = {str(r[0]).strip() for r in rows(wb, sh + "-annotation")[2:] if r[0]}
site["gojo_sp"] = {str(r[0]).strip() for r in rows(wb, "SP-MPE-annotation")[2:] if r[0]}
hit = pd.DataFrame({k: [c in v for c in smp.index] for k, v in site.items()}, index=smp.index).groupby(smp["sample"]).sum()
hit["n_cells"] = smp["sample"].value_counts(); print(hit)
main = hit[list(site)].idxmax(axis=1).where(hit[list(site)].max(axis=1) > 0, "none"); hit["used_as"] = main
assert ((hit[list(site)] > 0).sum(axis=1) <= 1).all(), "有样本同时出现在两个部位的注释里"
hit.to_csv(E / "data/truth/gojo_sample_site.tsv", sep="\t")
src = E / "data/inputs/gojo_ependymoma"
for name in ("gojo_pf", "gojo_st"):
    d = E / "data/inputs" / name; d.mkdir(exist_ok=True)
    m = smp[smp["sample"].map(main) == name]
    (d / "cells.txt").write_text("\n".join(m.index) + "\n"); (d / "genes.txt").write_text((src / "genes.txt").read_text()); m.to_csv(d / "cell_meta.tsv", sep="\t")
    (d / "说明.md").write_text("只供打分用的细胞子集（t02_build_truth.py 生成），没有在它上面跑 NMF。\n")
    lk = E / "data/preprocessed" / f"{name}.h5ad"
    if not lk.exists(): lk.symlink_to("gojo_ependymoma.h5ad")

ov = []
for s, (sc, sig) in T.items():
    pd.DataFrame({k: pd.Series(v) for k, v in sig.items()}).to_csv(OUT / f"{s}.csv", index=False)
    var = set(ad.read_h5ad(E / "data/preprocessed" / f"{sc}.h5ad", backed="r").var_names); hv = set((E / "data/inputs" / sc / "genes.txt").read_text().split())
    for k, v in sig.items():
        g = v[:50]; ov.append(dict(sigset=s, scoring=sc, truth=k, n_listed=len(v), n_used=len(g), n_in_data=sum(x in var for x in g), n_in_hvg=sum(x in hv for x in g), missing=",".join(x for x in g if x not in var)))
ov = pd.DataFrame(ov); ov.to_csv(E / "data/truth/truth_overview.tsv", sep="\t", index=False); pd.set_option("display.width", 220); print(ov.to_string())
