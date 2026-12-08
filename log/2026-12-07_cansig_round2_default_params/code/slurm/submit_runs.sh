#!/bin/bash
# submit_runs.sh —— 提交全部 NMF 运行。每张任务表一行，资源按方法的实际需要给。
# 用法：bash slurm/submit_runs.sh        （可以重复执行：已完成的运行会自动跳过）
#
#   任务表        分区      内存   时限        并发   说明
#   fast.tsv      regular   8G     12 小时     150    快速方法（3318 行，分 4 段提交）
#   nmfpkg.tsv    regular   24G    48 小时     60     brunet / nsNMF（稠密矩阵，迭代上限 10000）
#   cogaps.tsv    long      7G     10 天       64     CoGAPS 默认 50000 次迭代（long 分区每人内存上限 500G）
#   spectra.tsv   regular   24G    24 小时     35     Spectra，4 线程
#   genenmf.tsv   regular   32G    24 小时     —      GeneNMF 两个变体
set -euo pipefail
P=<NMFBENCH_ROOT>/cansig_pilot
mkdir -p $P/logs/runs
n() { echo $(( $(wc -l < "$P/tasks/$1") - 1 )); }
sub() {  # sub <作业名> <任务表> <分区> <内存> <时限> <并发> [额外的 sbatch 参数]
  local name=$1 table=$2 part=$3 mem=$4 time=$5 conc=$6; shift 6
  local total; total=$(n "$table")
  for (( off = 0; off < total; off += 1000 )); do
    local len=$(( total - off < 1000 ? total - off : 1000 ))
    sbatch --parsable -J "$name" -p "$part" --mem="$mem" --time="$time" --array=1-${len}%${conc} \
      --export=ALL,TASKS=$P/tasks/$table,OFFSET=$off "$@" $P/slurm/run_array.sbatch
  done
}
echo "fast:    $(sub nmf_fast fast.tsv regular 8G 12:00:00 150 | tr '\n' ' ')"
echo "nmfpkg:  $(sub nmf_pkg nmfpkg.tsv regular 24G 48:00:00 60)"
echo "cogaps:  $(sub nmf_cogaps cogaps.tsv long 7G 10-00:00:00 64)"
echo "spectra: $(NTHREADS=4 sub nmf_spectra spectra.tsv regular 24G 24:00:00 35 --cpus-per-task=4)"
echo "genenmf: $(sbatch --parsable --array=1-$(n genenmf.tsv) $P/slurm/run_genenmf.sbatch)"
