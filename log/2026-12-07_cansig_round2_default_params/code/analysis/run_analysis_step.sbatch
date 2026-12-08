#!/bin/bash -l
#SBATCH --partition=regular
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=08:00:00
#SBATCH --output=<NMFBENCH_ROOT>/cansig_pilot/logs/analysis/%x-%A_%a.out
# 通用分析步骤：读取 $TASKS 中的第 $SLURM_ARRAY_TASK_ID 行（step a b），调用 run_analysis.sh
read -r STEP A B < <(awk -v n="$SLURM_ARRAY_TASK_ID" 'NR == n + 1' "$TASKS")
[ "$B" = "-" ] && B=""
<NMFBENCH_ROOT>/cansig_pilot/analysis/run_analysis.sh $STEP $A $B
