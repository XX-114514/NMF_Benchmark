#!/bin/bash
# run_one_task.sh —— 运行 tasks.tsv 中的一行（一个 方法 × 场景 × K × 种子），然后生成说明
#
# 用法：run_one_task.sh <tasks.tsv> <行号（从 1 开始，不含表头）>
# 在 Slurm 数组任务中，行号就是 $SLURM_ARRAY_TASK_ID。
#
# 运行环境（与 T/NK 预实验相同）：
#   scrna_r_full.sif 镜像（R 4.3.3 + NMF/RcppML/CoGAPS/log1pNMF/fastTopics/RcppPlanc，库在 /opt/rlib/nmf_r43）
#   + 绑定进来的 nmf_py Python 环境（scikit-learn 1.9.1、cnmf、anndata）
set -euo pipefail

TASKS=$1; LINE=$2
read -r TASK_ID SCENARIO METHOD K SEED < <(awk -v n="$LINE" 'NR == n + 1' "$TASKS")
[ -n "${METHOD:-}" ] || { echo "第 $LINE 行不存在"; exit 1; }

PILOT=<PROJECT_ROOT>/cansig_pilot
OUT=<PROJECT_ROOT>/runs/$SCENARIO/$METHOD/K${K}_s${SEED}
if [ -f "$OUT/run_info.json" ]; then echo "[跳过] $OUT 已完成"; exit 0; fi
mkdir -p "$OUT"

IMG=<ENV_ROOT>/images/scrna_r_full.sif
PYENV=<SCRATCH>/envimg_build/nmfpy_unpacked/opt/envs/nmf_py
TMPW=${TMPDIR:-/tmp}/cansig_pilot_${TASK_ID}_$$; mkdir -p "$TMPW"
module load apptainer/1.4.1
run_in_env() {
  apptainer exec --bind <STORAGE>,/tmp --bind "$PYENV":/opt/envs/nmf_py \
    --env R_LIBS=/opt/rlib/nmf_r43,OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1,MKL_NUM_THREADS=1,NUMBA_CACHE_DIR=$TMPW/numba,MPLCONFIGDIR=$TMPW/mpl,PYTHONDONTWRITEBYTECODE=1,TMPDIR=$TMPW \
    "$IMG" "$@"
}
PY=/opt/envs/nmf_py/bin/python
RS=/opt/envs/scrna_r_full/bin/Rscript

echo "[任务 $TASK_ID] $METHOD · $SCENARIO · K=$K · 种子 $SEED · $(date)"
cd "$PILOT/methods"
case "$METHOD" in
  sklearn_fro|sklearn_kl|sklearn_fro_varnorm|sklearn_fro_long) run_in_env $PY run_sklearn.py "$SCENARIO" "$METHOD" "$K" "$SEED" "$OUT" ;;
  cNMF)        run_in_env $PY run_cnmf.py "$SCENARIO" "$K" "$SEED" "$OUT" ;;
  cNMF_n100)   run_in_env $PY run_cnmf.py "$SCENARIO" "$K" "$SEED" "$OUT" 100 ;;
  NMF_brunet)  run_in_env $RS run_nmf_brunet.R "$SCENARIO" "$K" "$SEED" "$OUT" ;;
  NMF_nsNMF)   run_in_env $RS run_nmf_nsnmf.R "$SCENARIO" "$K" "$SEED" "$OUT" ;;
  RcppML)      run_in_env $RS run_rcppml.R "$SCENARIO" "$K" "$SEED" "$OUT" ;;
  CoGAPS)      run_in_env $RS run_cogaps.R "$SCENARIO" "$K" "$SEED" "$OUT" ;;
  log1pNMF)    run_in_env $RS run_log1pnmf.R "$SCENARIO" "$K" "$SEED" "$OUT" ;;
  fastTopics)  run_in_env $RS run_fasttopics.R "$SCENARIO" "$K" "$SEED" "$OUT" ;;
  LIGER_iNMF)  run_in_env $RS run_liger_inmf.R "$SCENARIO" "$K" "$SEED" "$OUT" ;;
  *) echo "未知方法 $METHOD"; exit 1 ;;
esac

run_in_env $PY describe_run.py "$OUT" "$SCENARIO"
rm -rf "$TMPW"
echo "[完成] $(date)"
