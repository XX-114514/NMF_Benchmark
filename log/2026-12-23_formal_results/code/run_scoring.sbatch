#!/bin/bash -l
#SBATCH --partition=regular
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=08:00:00
#SBATCH --output=<NMFBENCH_ROOT>/ext_pilot/logs/analysis/%x-%A_%a.out
# 用法：sbatch --array=1-7 --export=ALL,STEP=s09 run_scoring.sbatch
set -euo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
E=<NMFBENCH_ROOT>/ext_pilot
read -r A B < <(awk -v n="$SLURM_ARRAY_TASK_ID" 'NR == n + 1' $E/analysis/scoring_tasks.tsv)
cd $E; <PANCANCER_ROOT>/envs/conda/scanpy/bin/python -I $E/analysis/run_scoring.py $STEP $A $B
