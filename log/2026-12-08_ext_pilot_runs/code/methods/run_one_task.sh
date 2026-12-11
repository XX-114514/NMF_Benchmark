#!/bin/bash
# run_one_task.sh —— 运行 tasks.tsv 中的一行（一个 方法 × 场景 × K × 种子），然后生成说明
#
# 用法：run_one_task.sh <tasks.tsv> <行号（从 1 开始，不含表头）>
# 在 Slurm 数组任务中，行号就是 $SLURM_ARRAY_TASK_ID。
#
# 各方法参数一律用软件默认值（见 docs/参数对照表.md），输出到 runs/<场景>/<方法>/K<k>_s<种子>/。
# 运行环境（镜像与 Python 环境沿用已有的，只是软件环境，与参数无关）：
#   scrna_r_full.sif 镜像：R 4.3.3（NMF/RcppML/CoGAPS/log1pNMF/fastTopics/RcppPlanc，库在 /opt/rlib/nmf_r43）
#   和 Python 环境 /opt/envs/nmf_py（scikit-learn 1.9.1、cnmf 1.7.1、schpf 0.5.0、scSpectra 0.2.1）
set -euo pipefail

TASKS=$1; LINE=$2
read -r TASK_ID SCENARIO METHOD K SEED < <(awk -v n="$LINE" 'NR == n + 1' "$TASKS")
[ -n "${METHOD:-}" ] || { echo "第 $LINE 行不存在"; exit 1; }

PILOT=<NMFBENCH_ROOT>/ext_pilot
OUT=<NMFBENCH_ROOT>/ext_pilot/runs/$SCENARIO/$METHOD/K${K}_s${SEED}
if [ -f "$OUT/run_info.json" ]; then echo "[跳过] $OUT 已完成"; exit 0; fi
mkdir -p "$OUT"

IMG=<PANCANCER_ROOT>/envs/images/scrna_r_full.sif
TMPW=${TMPDIR:-/tmp}/ext_pilot_${TASK_ID}_$$; mkdir -p "$TMPW"
module load apptainer/1.4.1
NT=${NTHREADS:-1}   # 线程数：默认单线程；只有 Spectra 的提交脚本会设成 4
run_in_env() {
  apptainer exec --bind <STORAGE_ROOT>,/tmp \
    --env R_LIBS=/opt/rlib/nmf_r43,OMP_NUM_THREADS=$NT,OPENBLAS_NUM_THREADS=$NT,MKL_NUM_THREADS=$NT,NUMBA_CACHE_DIR=$TMPW/numba,MPLCONFIGDIR=$TMPW/mpl,PYTHONDONTWRITEBYTECODE=1,TMPDIR=$TMPW \
    "$IMG" "$@"
}
PY=/opt/envs/nmf_py/bin/python
RS=/opt/envs/scrna_r_full/bin/Rscript

echo "[任务 $TASK_ID] $METHOD · $SCENARIO · K=$K · 种子 $SEED · $(date)"
cd "$PILOT/methods"
case "$METHOD" in
  sklearn_*)            run_in_env $PY run_sklearn.py "$SCENARIO" "$METHOD" "$K" "$SEED" "$OUT" ;;
  cNMF)                 run_in_env $PY run_cnmf.py "$SCENARIO" "$K" "$SEED" "$OUT" ;;
  NMF_brunet)           run_in_env $RS run_nmf_brunet.R "$SCENARIO" "$K" "$SEED" "$OUT" ;;
  NMF_nsNMF)            run_in_env $RS run_nmf_nsnmf.R "$SCENARIO" "$K" "$SEED" "$OUT" ;;
  RcppML)               run_in_env $RS run_rcppml.R "$SCENARIO" "$K" "$SEED" "$OUT" ;;
  CoGAPS)               run_in_env $RS run_cogaps.R "$SCENARIO" "$K" "$SEED" "$OUT" ${COGAPS_NITER:-} ;;
  log1pNMF)             run_in_env $RS run_log1pnmf.R "$SCENARIO" "$K" "$SEED" "$OUT" default ;;
  log1pNMF_randinit)    run_in_env $RS run_log1pnmf.R "$SCENARIO" "$K" "$SEED" "$OUT" randinit ;;
  log1pNMF_long)        run_in_env $RS run_log1pnmf.R "$SCENARIO" "$K" "$SEED" "$OUT" long ;;
  fastTopics)           run_in_env $RS run_fasttopics.R "$SCENARIO" "$K" "$SEED" "$OUT" topicscore ;;
  fastTopics_randinit)  run_in_env $RS run_fasttopics.R "$SCENARIO" "$K" "$SEED" "$OUT" random ;;
  scHPF)                run_in_env $PY run_schpf.py "$SCENARIO" "$K" "$SEED" "$OUT" ;;
  Spectra)              run_in_env $PY run_spectra.py "$SCENARIO" "$K" "$SEED" "$OUT" ${SPECTRA_EPOCHS:-} ;;
  LIGER_iNMF)           run_in_env $RS run_liger_inmf.R "$SCENARIO" "$K" "$SEED" "$OUT" ;;
  *) echo "未知方法 $METHOD"; exit 1 ;;
esac

run_in_env $PY describe_run.py "$OUT" "$SCENARIO"
rm -rf "$TMPW"
echo "[完成] $(date)"
