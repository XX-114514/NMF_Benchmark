#!/bin/bash -l
#SBATCH --output=<NMFBENCH_ROOT>/tb_atlas/logs/runs/%x-%A_%a.out
# run_array.sbatch —— 通用的数组作业：每个数组任务运行任务表 $TASKS 中的一行。
# 分区、内存、时限、CPU 数、数组范围都由 submit_runs.sh 在提交时指定，这里不写死。
<NMFBENCH_ROOT>/tb_atlas/methods/run_one_task.sh "$TASKS" "$SLURM_ARRAY_TASK_ID"
