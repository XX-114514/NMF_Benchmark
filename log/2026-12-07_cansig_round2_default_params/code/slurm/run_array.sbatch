#!/bin/bash -l
#SBATCH --cpus-per-task=1
#SBATCH --output=<NMFBENCH_ROOT>/cansig_pilot/logs/runs/%x-%A_%a.out
# run_array.sbatch —— 通用的数组作业：每个数组任务运行任务表 $TASKS 中的一行。
# 分区、内存、时限、数组范围都由 submit_runs.sh 在提交时指定，这里不写死。
# 任务表超过 1000 行时（集群的数组上限是 1000），用 OFFSET 分段：实际行号 = 数组编号 + OFFSET。
<NMFBENCH_ROOT>/cansig_pilot/methods/run_one_task.sh "$TASKS" $(( SLURM_ARRAY_TASK_ID + ${OFFSET:-0} ))
