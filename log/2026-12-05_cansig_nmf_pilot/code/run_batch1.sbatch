#!/bin/bash -l
#SBATCH --job-name=cansig_nmf
#SBATCH --partition=regular
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=06:00:00
#SBATCH --array=1-432%120
#SBATCH --output=<PROJECT_ROOT>/cansig_pilot/logs/batch1/%x-%A_%a.out
# 第一批：4 个 CanSig 场景 × 11 种方法；每个数组任务运行 tasks_batch1.tsv 中的一行，单核
<PROJECT_ROOT>/cansig_pilot/methods/run_one_task.sh \
  <PROJECT_ROOT>/cansig_pilot/tasks_batch1.tsv ${SLURM_ARRAY_TASK_ID}
