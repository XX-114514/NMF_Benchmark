#!/bin/bash
# submit_runs.sh —— 提交 NMF 运行。可以重复执行：已完成的运行（有 check.json）会自动跳过。
# 用法：bash slurm/submit_runs.sh <任务表名，不带 .tsv> [更多任务表名]
#
#   任务表       CPU  内存   时限      并发   说明
#   quick_tnk    1    48G    24 小时   6      T/NK，分钟级方法
#   slow_tnk     8    48G    48 小时   8      T/NK，小时级方法；8 线程（fastTopics、log1pNMF 用得上，sklearn KL 和 scHPF 基本用不上）
#   cnmf_tnk     8    96G    48 小时   2      T/NK，cNMF：8 个进程并行做 100 次分解
#   quick_b      1    20G    12 小时   8      B/浆细胞
#   slow_b       4    20G    48 小时   8      4 线程
#   cnmf_b       8    40G    48 小时   2
#   long_b       4    20G    48 小时   3      log1pNMF_long，4 线程
# 全部在 regular 分区（时限上限 48 小时）。
# 线程：分钟级方法单线程（与 CanSig 第二轮相同）。小时级方法给多线程，原因是玩具场景（3000 个细胞、K = 4）上
#   fastTopics 单线程要 263 秒，线性外推到 71 万细胞约 17 小时，K = 20 时会超过 48 小时的时限。
#   线程数只影响速度，不改变算法和参数；每次运行实际用的线程数记在 run_info.json。
# 内存没有先实测：T/NK 的稀疏矩阵约 7 GB，按"方法内部再留 3–4 份副本"估成 48G；B/浆细胞是它的 1/3。
#   实测峰值记在每次运行的 run_info.json 里；内存不足的任务会如实记为失败，再按实测值调高重跑。
# 并发定得低，是因为 regular 分区每人内存上限 3000G，12-08 晚另一个会话的 ext_* 作业已经占满；
#   这里全部加起来约 1.3 TB，不把额度全占掉。
set -euo pipefail
P=<NMFBENCH_ROOT>/tb_atlas
mkdir -p $P/logs/runs
for T in "$@"; do
  unset CNMF_WORKERS NTHREADS
  case $T in
    quick_tnk) A="-p regular -c 1 --mem=48G --time=24:00:00"; C=6 ;;
    slow_tnk)  A="-p regular -c 8 --mem=48G --time=48:00:00"; C=8; export NTHREADS=8 ;;
    cnmf_tnk)  A="-p regular -c 8 --mem=96G --time=48:00:00"; C=2; export CNMF_WORKERS=8 ;;
    quick_b)   A="-p regular -c 1 --mem=20G --time=12:00:00"; C=8 ;;
    slow_b)    A="-p regular -c 4 --mem=20G --time=48:00:00"; C=8; export NTHREADS=4 ;;
    cnmf_b)    A="-p regular -c 8 --mem=40G --time=48:00:00"; C=2; export CNMF_WORKERS=8 ;;
    long_b)    A="-p regular -c 4 --mem=20G --time=48:00:00"; C=3; export NTHREADS=4 ;;
    *) echo "未知任务表 $T"; exit 1 ;;
  esac
  N=$(( $(wc -l < $P/tasks/$T.tsv) - 1 ))
  J=$(sbatch --parsable -J tb_$T $A --array=1-${N}%${C} --export=ALL,TASKS=$P/tasks/$T.tsv $P/slurm/run_array.sbatch)
  echo "$(date '+%F %T')  $T  作业 $J  任务数 $N  并发 $C  参数 $A" | tee -a $P/logs/submitted_jobs.txt
done
