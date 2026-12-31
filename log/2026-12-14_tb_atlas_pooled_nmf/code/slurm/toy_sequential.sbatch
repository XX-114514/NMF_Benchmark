#!/bin/bash -l
#SBATCH --job-name=tb_toy_seq
#SBATCH --partition=interactive
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=<NMFBENCH_ROOT>/tb_atlas/logs/runs/%x-%j.out
# 玩具场景：顺序跑 toy.tsv 的每一行，只检查代码能否走通。cNMF 用 8 个进程，顺便测并行分工的路径。
P=<NMFBENCH_ROOT>/tb_atlas
export CNMF_WORKERS=8
N=$(( $(wc -l < $P/tasks/toy.tsv) - 1 ))
for i in $(seq 1 $N); do
  $P/methods/run_one_task.sh $P/tasks/toy.tsv $i || echo "[失败] 第 $i 行，退出码 $?"
done
