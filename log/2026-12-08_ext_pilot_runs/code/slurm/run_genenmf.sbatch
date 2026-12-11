#!/bin/bash -l
#SBATCH --job-name=nmf_genenmf
#SBATCH --partition=regular
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --output=<NMFBENCH_ROOT>/ext_pilot/logs/runs/%x-%A_%a.out
# run_genenmf.sbatch —— GeneNMF：tasks/genenmf.tsv 的每行 = 场景 × 种子 × 变体（cansig / default）。
# GeneNMF 0.4.0 需要 RcppML 0.3.x，所以用单独的 R 库 envs/rlib_genenmf（在 run_genenmf.R 里加载，不能和 nmf_r43 叠加）。
# 输出：runs/<场景>/GeneNMF/seed<种子>/ 或 runs/<场景>/GeneNMF_default/seed<种子>/
set -euo pipefail
ROOT=<NMFBENCH_ROOT>
read -r TID SC NC SEED VARIANT < <(awk -v n="$SLURM_ARRAY_TASK_ID" 'NR == n + 1' "$ROOT/ext_pilot/tasks/genenmf.tsv")
[ "$VARIANT" = "cansig" ] && METHOD=GeneNMF || METHOD=GeneNMF_default
OUT=$ROOT/ext_pilot/runs/$SC/$METHOD/seed$SEED
module load apptainer/1.4.1
apptainer exec --bind <STORAGE_ROOT>,/tmp --env OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1 \
  <PANCANCER_ROOT>/envs/images/scrna_r_full.sif /opt/envs/scrna_r_full/bin/Rscript \
  $ROOT/ext_pilot/methods/run_genenmf.R "$SC" "$NC" "$SEED" "$OUT" "$VARIANT"
