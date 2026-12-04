#!/bin/bash -l
#SBATCH --job-name=genenmf2
#SBATCH --partition=regular
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --array=1-30
#SBATCH --output=<PROJECT_ROOT>/cansig_pilot/logs/genenmf/%x-%A_%a.out
# GeneNMF（CanSig 口径）：每行 = 场景 × 种子；种子 123 是 multiNMF 的默认值，等同于 CanSig 的实际运行
set -euo pipefail
T=<PROJECT_ROOT>/cansig_pilot/tasks_genenmf2.tsv
read -r TID SC NC SEED < <(awk -v n="$SLURM_ARRAY_TASK_ID" 'NR == n + 1' "$T")
OUT=<PROJECT_ROOT>/runs/$SC/GeneNMF/seed$SEED
module load apptainer/1.4.1
apptainer exec --bind <STORAGE>,/tmp --env OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1 \
  <ENV_ROOT>/images/scrna_r_full.sif /opt/envs/scrna_r_full/bin/Rscript \
  <PROJECT_ROOT>/cansig_pilot/methods/run_genenmf.R "$SC" "$NC" "$SEED" "$OUT"
