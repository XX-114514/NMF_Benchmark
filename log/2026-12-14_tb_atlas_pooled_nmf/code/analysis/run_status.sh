#!/bin/bash
# run_status.sh —— 汇总运行情况：先在宿主机上用 sacct 导出每个已提交作业的状态，再在镜像里运行 s01_run_status.py。
# 用法：bash analysis/run_status.sh [任务表名 ...]    随时可以运行，运行多少次都行；结果覆盖写到 reports/run_status/。
set -euo pipefail
P=<NMFBENCH_ROOT>/tb_atlas
mkdir -p $P/reports/run_status/sacct
grep -v "已取消" $P/logs/submitted_jobs.txt | awk '$4 == "作业" {print $5}' | while read -r J; do
  sacct -j "$J" -n -P -o JobID,State,Elapsed,MaxRSS,NodeList,ExitCode > $P/reports/run_status/sacct/$J.txt || true
done
<PANCANCER_ROOT>/envs/bin/nmf_py-python -I $P/analysis/s01_run_status.py "$@"
