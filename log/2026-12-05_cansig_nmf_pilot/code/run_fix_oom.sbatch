#!/bin/bash -l
#SBATCH --job-name=cansig_oomfix
#SBATCH --partition=regular
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=06:00:00
#SBATCH --array=1-26
#SBATCH --output=<PROJECT_ROOT>/cansig_pilot/logs/batch2/%x-%A_%a.out
# 第二批：6 个外部数据集的核心网格
<PROJECT_ROOT>/cansig_pilot/methods/run_one_task.sh \
  <PROJECT_ROOT>/cansig_pilot/tasks_fix_oom.tsv $(( SLURM_ARRAY_TASK_ID + ${OFFSET:-0} ))
