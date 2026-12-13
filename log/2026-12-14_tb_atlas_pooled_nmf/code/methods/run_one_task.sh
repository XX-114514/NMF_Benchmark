#!/bin/bash
# run_one_task.sh —— 运行任务表中的一行（一个 方法 × 场景 × K × 种子），然后生成说明
#
# 用法：run_one_task.sh <tasks.tsv> <行号（从 1 开始，不含表头）>
# 在 Slurm 数组任务中，行号就是 $SLURM_ARRAY_TASK_ID。
#
# tb_atlas 版（2026-12-08）：从 cansig_pilot/methods/run_one_task.sh 改来。
# 各方法参数与 CanSig 第二轮完全相同（软件默认值，见 docs/设计与参数.md），输出到 runs/<场景>/<方法>/K<k>_s<种子>/。
# 运行环境：scrna_r_full.sif 镜像（R 4.3.3 + /opt/rlib/nmf_r43；Python 环境 /opt/envs/nmf_py）。
set -euo pipefail

TASKS=$1; LINE=$2
read -r TASK_ID SCENARIO METHOD K SEED < <(awk -v n="$LINE" 'NR == n + 1' "$TASKS")
[ -n "${METHOD:-}" ] || { echo "第 $LINE 行不存在"; exit 1; }

PILOT=<NMFBENCH_ROOT>/tb_atlas
OUT=$PILOT/runs/$SCENARIO/$METHOD/K${K}_s${SEED}
if [ -f "$OUT/check.json" ]; then echo "[跳过] $OUT 已完成"; exit 0; fi
if [ -d "$OUT" ]; then echo "[清理] $OUT 有上次没跑完的残留，删除后重跑"; rm -rf "$OUT"; fi
mkdir -p "$OUT"

IMG=<PANCANCER_ROOT>/envs/images/scrna_r_full.sif
TMPW=${TMPDIR:-/tmp}/tb_atlas_${TASK_ID}_$$; mkdir -p "$TMPW"
module load apptainer/1.4.1
NT=${NTHREADS:-1}   # 线程数：默认单线程（与 CanSig 第二轮一致）；cNMF 另用 CNMF_WORKERS 个进程并行做重复分解。
                    # 小时级方法的任务表会设 NTHREADS > 1：fastTopics（nc）和 log1pNMF（threads）按这个数开线程，
                    # BLAS / numba 也用这个数。线程数不改变算法和参数，实际值记在 run_info.json 的 threads 里。
                    # LC_ALL=C.UTF-8：否则 R 在 C locale 下会把 run_info.json 里的中文写成 <e6><af>... 这样的转义
run_in_env() {
  apptainer exec --bind <STORAGE_ROOT>,/tmp \
    --env LC_ALL=C.UTF-8,LANG=C.UTF-8,NUMBA_NUM_THREADS=$NT,METHOD_THREADS=$NT,R_LIBS=/opt/rlib/nmf_r43,OMP_NUM_THREADS=$NT,OPENBLAS_NUM_THREADS=$NT,MKL_NUM_THREADS=$NT,NUMBA_CACHE_DIR=$TMPW/numba,MPLCONFIGDIR=$TMPW/mpl,PYTHONDONTWRITEBYTECODE=1,TMPDIR=$TMPW,CNMF_WORKERS=${CNMF_WORKERS:-1} \
    "$IMG" "$@"
}
PY=/opt/envs/nmf_py/bin/python
RS=/opt/envs/scrna_r_full/bin/Rscript

echo "[任务 $TASK_ID] $METHOD · $SCENARIO · K=$K · 种子 $SEED · $(date) · 节点 $(hostname) · 作业 ${SLURM_JOB_ID:-无}"
START=$(date +%s)
cd "$PILOT/methods"
case "$METHOD" in
  sklearn_*)            run_in_env $PY run_sklearn.py "$SCENARIO" "$METHOD" "$K" "$SEED" "$OUT" ;;
  cNMF)                 run_in_env $PY run_cnmf.py "$SCENARIO" "$K" "$SEED" "$OUT" ;;
  RcppML)               run_in_env $RS run_rcppml.R "$SCENARIO" "$K" "$SEED" "$OUT" ;;
  log1pNMF)             run_in_env $RS run_log1pnmf.R "$SCENARIO" "$K" "$SEED" "$OUT" default ;;
  log1pNMF_randinit)    run_in_env $RS run_log1pnmf.R "$SCENARIO" "$K" "$SEED" "$OUT" randinit ;;
  log1pNMF_long)        run_in_env $RS run_log1pnmf.R "$SCENARIO" "$K" "$SEED" "$OUT" long ;;
  fastTopics)           run_in_env $RS run_fasttopics.R "$SCENARIO" "$K" "$SEED" "$OUT" topicscore ;;
  fastTopics_randinit)  run_in_env $RS run_fasttopics.R "$SCENARIO" "$K" "$SEED" "$OUT" random ;;
  scHPF)                run_in_env $PY run_schpf.py "$SCENARIO" "$K" "$SEED" "$OUT" ;;
  LIGER_iNMF)           run_in_env $RS run_liger_inmf.R "$SCENARIO" "$K" "$SEED" "$OUT" ;;
  *) echo "未知方法 $METHOD（缩减轨道的 Spectra、brunet、nsNMF、CoGAPS 这次不跑）"; exit 1 ;;
esac
echo "[方法结束] 含读写共 $(( $(date +%s) - START )) 秒"
echo $(( $(date +%s) - START )) > "$OUT/wall_seconds_total.txt"

run_in_env $PY describe_run.py "$OUT" "$SCENARIO"
rm -rf "$TMPW"
echo "[完成] $(date)"
