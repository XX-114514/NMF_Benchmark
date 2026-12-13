#!/bin/bash
# resubmit.sh —— 用新的资源重新提交任务表里的指定行（失败的任务）。已完成的运行（有 check.json）仍会自动跳过。
# 用法：bash slurm/resubmit.sh <任务表名> <数组行号，如 3,10,17 或 1-7> <并发> <线程数> <cNMF 进程数或 0> <sbatch 资源参数...>
# 记录格式与 submit_runs.sh 相同（logs/submitted_jobs.txt），所以 analysis/run_status.sh 会用最新一次提交的状态覆盖旧状态。
set -euo pipefail
P=<NMFBENCH_ROOT>/tb_atlas
T=$1; IDX=$2; C=$3; NT=$4; W=$5; shift 5
unset CNMF_WORKERS NTHREADS
if [ "$NT" -gt 1 ]; then export NTHREADS=$NT; else NT=1; fi   # 0 或 1 都按单线程（12-09：传 0 会让 NUMBA 线程数为 0 而立即报错）
if [ "$W" -gt 0 ]; then export CNMF_WORKERS=$W; fi
J=$(sbatch --parsable -J tb_$T "$@" --array=${IDX}%${C} --export=ALL,TASKS=$P/tasks/$T.tsv $P/slurm/run_array.sbatch)
echo "$(date '+%F %T')  $T  作业 $J  重新提交行 $IDX  并发 $C  线程 $NT  cNMF进程 $W  参数 $*" | tee -a $P/logs/submitted_jobs.txt
