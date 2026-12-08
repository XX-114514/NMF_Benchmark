#!/bin/bash
# 依次提交分析作业链：s06（4 个主场景）→ s05（16 个组合）→ s04、s07 → s08
# 用法：bash analysis/submit_analysis.sh [等待的作业号，冒号分隔]   给了作业号就等它们全部结束后再开始
# 可以重复执行：每次都按 runs/ 里当时已完成的运行重新计算全部报告。
set -e
P=<NMFBENCH_ROOT>/cansig_pilot
n() { echo $(( $(wc -l < $1) - 1 )); }
DEP=${1:+--dependency=afterany:$1}
A=$(sbatch --parsable -J an_s06 $DEP --array=1-$(n $P/analysis/analysis_tasks.tsv) --export=ALL,TASKS=$P/analysis/analysis_tasks.tsv $P/analysis/run_analysis_step.sbatch)
B=$(sbatch --parsable -J an_s05 --dependency=afterok:$A --array=1-$(n $P/analysis/analysis_s05.tsv) --export=ALL,TASKS=$P/analysis/analysis_s05.tsv $P/analysis/run_analysis_step.sbatch)
C=$(sbatch --parsable -J an_s04s07 --dependency=afterok:$B --array=1-$(n $P/analysis/analysis_s04s07.tsv) --export=ALL,TASKS=$P/analysis/analysis_s04s07.tsv $P/analysis/run_analysis_step.sbatch)
D=$(sbatch --parsable -J an_s08 --dependency=afterok:$C --mem=16G --time=01:00:00 --wrap "$P/analysis/run_analysis.sh s08" -o $P/logs/analysis/s08-%j.out)
echo "s06=$A s05=$B s04s07=$C s08=$D"
