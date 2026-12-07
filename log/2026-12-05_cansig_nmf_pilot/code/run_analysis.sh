#!/bin/bash
# run_analysis.sh —— 所有运行结束后的分析流水线（顺序很重要）
#   s06 跨种子共识（生成 *_seedconsensus，供 s05 打分）→ s04 自行比对 → s05 CanSig 打分 → s07 选 K → s08 总报告
# 用法：run_analysis.sh <步骤> [参数]   在 Slurm 中逐步调用（见 run_analysis.sbatch）
set -euo pipefail
cd <PROJECT_ROOT>
SC=<ENV_ROOT>/conda/scanpy/bin/python      # 有 scanpy（CanSig 打分需要）
NP=<ENV_ROOT>/conda/nmf_py/bin/python      # 有 matplotlib、tabulate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLCONFIGDIR=${TMPDIR:-/tmp}/mpl
case "$1" in
  s06) $NP -I cansig_pilot/scripts/s06_seed_consensus.py "$2" ;;
  s04) $NP -I cansig_pilot/scripts/s04_self_compare.py "$2" ;;
  s05) $SC -I cansig_pilot/scripts/s05_cansig_score.py "$2" "$3" ;;
  s07) $NP -I cansig_pilot/scripts/s07_k_selection.py "$2" ;;
  s08) $NP -I cansig_pilot/scripts/s08_summary_report.py ;;
esac
