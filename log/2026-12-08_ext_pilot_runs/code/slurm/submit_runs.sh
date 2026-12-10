#!/bin/bash
# submit_runs.sh —— 提交 ext_pilot 的 NMF 运行（资源与第一批 cansig_pilot/slurm/submit_runs.sh 相同）。
# 用法：bash slurm/submit_runs.sh fast <起始行> <结束行>   提交 fast.tsv 的一段（每 1000 行一个数组作业）
#       bash slurm/submit_runs.sh rest                    提交 nmfpkg、spectra、genenmf
# 分段的原因：regular 分区每人最多同时排 5000 个任务，而 fast.tsv 有 7359 行。已完成的运行会自动跳过，可以重复提交。
#   fast.tsv 8G/12 小时；nmfpkg.tsv 24G/48 小时；spectra.tsv 24G/24 小时、4 线程；genenmf.tsv 32G/24 小时
#   cogaps.tsv 暂不提交（见 tasks/make_tasks.py 的说明）
set -euo pipefail
P=<NMFBENCH_ROOT>/ext_pilot
n() { echo $(( $(wc -l < "$P/tasks/$1") - 1 )); }
sub() {  # sub <作业名> <任务表> <内存> <时限> <并发> <起始行> <结束行> [额外的 sbatch 参数]
  local name=$1 table=$2 mem=$3 time=$4 conc=$5 from=$6 to=$7; shift 7
  local total; total=$(n "$table"); (( to > total )) && to=$total
  for (( off = from; off < to; off += 1000 )); do
    local len=$(( to - off < 1000 ? to - off : 1000 ))
    sbatch --parsable -J "$name" -p regular --mem="$mem" --time="$time" --array=1-${len}%${conc} \
      --export=ALL,TASKS=$P/tasks/$table,OFFSET=$off "$@" $P/slurm/run_array.sbatch
  done
}
case "${1:-}" in
  fast) echo "fast $2–$3: $(sub ext_fast fast.tsv 8G 12:00:00 150 "$2" "$3" | tr '\n' ' ')" ;;
  rest) echo "nmfpkg:  $(sub ext_pkg nmfpkg.tsv 24G 48:00:00 60 0 100000)"
        echo "spectra: $(NTHREADS=4 sub ext_spectra spectra.tsv 24G 24:00:00 35 0 100000 --cpus-per-task=4)"
        echo "genenmf: $(sbatch --parsable -J ext_genenmf --array=1-$(n genenmf.tsv) $P/slurm/run_genenmf.sbatch)" ;;
  *) echo "用法见脚本开头"; exit 1 ;;
esac
