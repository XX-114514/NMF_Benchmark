#!/bin/bash -l
#SBATCH --partition=regular
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=12:00:00
#SBATCH --output=<NMFBENCH_ROOT>/cansig_pilot/logs/analysis/%x-%A_%a.out
# 扰动数据评分 g01：第 $SLURM_ARRAY_TASK_ID 个场景
S=(sciplex2_a549 adamson_upr cook_a549 cook_du145 cook_mcf7 cook_ovca420)
cd <NMFBENCH_ROOT>
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
<PANCANCER_ROOT>/envs/conda/scanpy/bin/python -I cansig_pilot/perturb/g01_perturb_score.py ${S[$SLURM_ARRAY_TASK_ID]}
