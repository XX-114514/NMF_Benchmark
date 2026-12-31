"""
run_scoring.py —— 用 cansig_pilot 的评分代码给 ext_pilot 的 6 个文献签名场景打分（2026-12-23）

不复制、不改动原脚本：只在运行时把它们的根目录、签名集换成 ext_pilot 的，所以评分口径与 CanSig 数据完全相同。
用法：python -I run_scoring.py s05|s09 <签名集> <发现场景>；python -I run_scoring.py s10
输出：ext_pilot/reports/{cansig_scores,nmf_scores}/
"""
import sys
from pathlib import Path
E = Path("<NMFBENCH_ROOT>/ext_pilot"); A = E.parent / "cansig_pilot/analysis"
sys.path[:0] = [str(A), str(A / "scoring")]
SETS = {s: dict(annotation=f"annotations/{s}.csv", k=k, scoring=sc, scenarios=[d], cansig_dir="none") for s, k, sc, d in (
    ("venteicher_3", 3, "venteicher_astrocytoma", "venteicher_astrocytoma"), ("tirosh_3", 3, "tirosh_oligodendroglioma", "tirosh_oligodendroglioma"),
    ("filbin_3", 3, "filbin_h3k27m", "filbin_h3k27m"), ("raghavan_3", 3, "raghavan_pdac", "raghavan_pdac"), ("vangalen_6", 6, "vangalen_aml", "vangalen_aml"),
    ("gojo_pf7", 7, "gojo_pf", "gojo_ependymoma"), ("gojo_st8", 8, "gojo_st", "gojo_ependymoma"))}
SHORT = {"venteicher_astrocytoma": "Venteicher", "tirosh_oligodendroglioma": "Tirosh", "filbin_h3k27m": "Filbin", "raghavan_pdac": "Raghavan", "vangalen_aml": "vanGalen", "gojo_ependymoma": "Gojo"}

if __name__ == "__main__":
    step, sys.argv = sys.argv[1], [sys.argv[0]] + sys.argv[2:]
    if step in ("s05", "s09"):
        import s05_cansig_score as s05
        s05.ROOT, s05.ZENODO, s05.SIGNATURE_SETS = E, E / "data/truth", SETS      # CANSIG（打分函数）仍指向原处
        if step == "s09":
            import s09_nmf_score as m; m.ROOT = E; m.s05 = s05
        else:
            m = s05
    else:
        import s10_nmf_score_report as m
        m.ROOT, m.IN, m.OUT, m.SHORT = E, E / "reports/nmf_scores", E / "reports/nmf_scores/summary", SHORT; m.OUT.mkdir(parents=True, exist_ok=True)
    m.main()
