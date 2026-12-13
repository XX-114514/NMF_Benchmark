#!/bin/bash -l
#SBATCH --job-name=tb_toy_thr
#SBATCH --partition=interactive
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=01:00:00
#SBATCH --output=<NMFBENCH_ROOT>/tb_atlas/logs/runs/%x-%j.out
# 玩具场景：用 8 线程重跑 fastTopics_randinit（第 10 行）和 log1pNMF（第 11 行），检查多线程路径，并与单线程耗时对照。
P=<NMFBENCH_ROOT>/tb_atlas
export NTHREADS=8
for i in 10 11; do $P/methods/run_one_task.sh $P/tasks/toy.tsv $i || echo "[失败] 第 $i 行，退出码 $?"; done
