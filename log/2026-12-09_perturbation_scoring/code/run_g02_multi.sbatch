#!/bin/bash -l
#SBATCH --job-name=g02_detect
#SBATCH --partition=interactive
#SBATCH --cpus-per-task=10
#SBATCH --mem=60G
#SBATCH --time=12:00:00
#SBATCH --output=<NMFBENCH_ROOT>/cansig_pilot/logs/analysis/%x-%j.out
# 扰动数据直接检测 g02：regular 分区内存配额被占满时用。一个作业里并行跑参数给出的各个场景，每个场景一个进程、一份日志。
cd <NMFBENCH_ROOT>
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for s in "$@"; do
  <PANCANCER_ROOT>/envs/conda/scanpy/bin/python -I cansig_pilot/perturb/g02_perturb_detect.py $s \
    > cansig_pilot/logs/analysis/g02_detect-${SLURM_JOB_ID}_$s.out 2>&1 &
done
wait
