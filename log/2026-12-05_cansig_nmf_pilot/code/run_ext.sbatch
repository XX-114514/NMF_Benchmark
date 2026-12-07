#!/bin/bash -l
#SBATCH --job-name=cansig_ext
#SBATCH --partition=regular
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --array=1-1000%150
#SBATCH --output=<PROJECT_ROOT>/cansig_pilot/logs/ext/%x-%A_%a.out
# 扩展实验：种子一致性、K 的探索、cNMF_n100、长迭代
<PROJECT_ROOT>/cansig_pilot/methods/run_one_task.sh \
  <PROJECT_ROOT>/cansig_pilot/tasks_ext.tsv $(( SLURM_ARRAY_TASK_ID + ${OFFSET:-0} ))
