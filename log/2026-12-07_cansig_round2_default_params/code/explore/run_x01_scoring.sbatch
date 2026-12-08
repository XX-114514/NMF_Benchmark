#!/bin/bash -l
#SBATCH --partition=regular
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --output=<NMFBENCH_ROOT>/cansig_pilot/logs/analysis/%x-%A_%a.out
# 探索实验 x01 的评分：对 runs_explore 里的元程序用 s09（v1.3）打分，输出到 reports/nmf_scores_explore
read -r STEP A B C < <(awk -v n="$SLURM_ARRAY_TASK_ID" 'NR == n + 1' <NMFBENCH_ROOT>/cansig_pilot/explore/x01_scoring_tasks.tsv)
cd <NMFBENCH_ROOT>
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
<PANCANCER_ROOT>/envs/conda/scanpy/bin/python -I cansig_pilot/analysis/s09_nmf_score.py $A $B $C
