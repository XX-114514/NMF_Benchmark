#!/bin/bash
# submit_g30s.sh —— 提交 g30s 场景（用户 12-14：细胞和候选基因与 g30 相同，HVG 改用 CanSig 的规则：log2(1+CP100k)、scanpy seurat、按样本分批；主场景和 g30 保留作对照）。
# 方法、参数、K、种子与主场景完全相同。细胞数与 g30 相同（T/NK 504,135，B 201,819），资源沿用 g30（Claude 定；HVG 不同，非零数可能不同，跑完后核对）；
# 所有作业依赖输入构建作业（DEP，默认 31677506）成功后才开始。下面的表是 g30 的资源依据，原样保留：
# 方法、参数、K、种子与主场景完全相同；资源按主场景实测的峰值内存和耗时、再按细胞数比例缩放（Claude 定）：
#   T/NK g30 504,135 个细胞，非零数是主场景的 0.72 倍；B/浆细胞 g30 201,819 个细胞，约 0.92 倍。
#
#   任务表          CPU  内存          时限   并发  依据（主场景实测）
#   quick_tnk_g30s   1    40G           24h    10    最大峰值 36.5 GB（LIGER）
#   slow_tnk_g30s    8    64G           48h    8     sklearn_kl 42.6 GB / 17.4 h；fastTopics_randinit 68.5 GB / 36.7 h
#   ft_tnk_g30s      1    64G           48h    7     fastTopics 只能单线程：58–60 GB，28–37 h
#   schpf_tnk_g30s   8    按 K 分别申请  48h    —     scHPF 峰值随 K 线性增长（约 22 GB/K）×0.72，再加约 15%
#   cnmf_tnk_g30s    8    128G          48h    3     作业峰值 70–86 GB，K=20 用 33.8 h
#   long_tnk_g30s    16   80G           48h    7     log1pNMF_long K=6/8 用 47 h（8 线程）；改 16 线程，超时则自动转 long 分区（afternotok）
#   quick_b_g30s     1    20G           12h    10    最大峰值 11.9 GB
#   slow_b_g30s      4    32G           48h    8     最大峰值 21.6 GB，最长 8.5 h
#   ft_b_g30s        1    32G           48h    7     单线程 19–20 GB，7–17 h
#   schpf_b_g30s     4    按 K 分别申请  48h    —     约 7 GB/K
#   cnmf_b_g30s      8    40G           48h    3     作业峰值 23 GB，K=20 用 19.1 h
#   long_b_g30s      8    32G           48h    7     4 线程时 K=20 用 45 h，改 8 线程
# 线程数只影响速度（玩具场景已核对结果相同），记在每次运行的 run_info.json。
set -euo pipefail
P=<NMFBENCH_ROOT>/tb_atlas
LOG=$P/logs/submitted_jobs.txt
sub() {  # sub <任务表> <数组范围> <并发> <线程> <cNMF进程> <sbatch 参数...>
  local T=$1 IDX=$2 C=$3 NT=$4 W=$5; shift 5
  unset CNMF_WORKERS NTHREADS
  if [ "$NT" -gt 1 ]; then export NTHREADS=$NT; fi
  if [ "$W" -gt 0 ]; then export CNMF_WORKERS=$W; fi
  local J
  J=$(sbatch --parsable -J tb_$T "$@" --array=${IDX}%${C} --export=ALL,TASKS=$P/tasks/$T.tsv $P/slurm/run_array.sbatch)
  echo "$(date '+%F %T')  $T  作业 $J  行 $IDX  并发 $C  线程 $NT  cNMF进程 $W  参数 $*" | tee -a $LOG >&2
  echo $J
}
DEP=${DEP:-31677506}
R="-p regular --time=48:00:00 --dependency=afterok:$DEP"
sub quick_tnk_g30s 1-98 10 1 0 --dependency=afterok:$DEP -p regular --time=24:00:00 -c 1 --mem=40G >/dev/null
sub slow_tnk_g30s  1-35 8  8 0 $R -c 8 --mem=64G >/dev/null
sub ft_tnk_g30s    1-7  7  1 0 $R -c 1 --mem=64G >/dev/null
sub cnmf_tnk_g30s  1-7  3  1 8 $R -c 8 --mem=128G >/dev/null
J=$(sub long_tnk_g30s 1-7 7 16 0 $R -c 16 --mem=80G)
for r in 1 2 3 4 5 6 7; do
  sub long_tnk_g30s $r 1 16 0 -p long --time=10-00:00:00 -c 16 --mem=80G --dependency=afternotok:${J}_$r >/dev/null
done
# scHPF：第 r 行 = K 的第 r 个（4,6,8,10,12,15,20）
TM=(0 86G 123G 160G 197G 234G 289G 380G)
BM=(0 40G 52G 68G 83G 98G 122G 160G)
for r in 1 2 3 4 5 6 7; do
  sub schpf_tnk_g30s $r 1 8 0 $R -c 8 --mem=${TM[$r]} >/dev/null
  sub schpf_b_g30s   $r 1 4 0 $R -c 4 --mem=${BM[$r]} >/dev/null
done
sub quick_b_g30s 1-98 10 1 0 --dependency=afterok:$DEP -p regular --time=12:00:00 -c 1 --mem=20G >/dev/null
sub slow_b_g30s  1-35 8  4 0 $R -c 4 --mem=32G >/dev/null
sub ft_b_g30s    1-7  7  1 0 $R -c 1 --mem=32G >/dev/null
sub cnmf_b_g30s  1-7  3  1 8 $R -c 8 --mem=40G >/dev/null
sub long_b_g30s  1-7  7  8 0 $R -c 8 --mem=32G >/dev/null
