#!/bin/bash -l
#SBATCH --job-name=g02_detect
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --output=<NMFBENCH_ROOT>/cansig_pilot/logs/analysis/%x-%A_%a.out
# 扰动数据直接检测 g02：第 $SLURM_ARRAY_TASK_ID 个场景
S=(sciplex2_a549 adamson_upr cook_a549 cook_du145 cook_mcf7 cook_ovca420 mixseq_pool24 jiang_tgfb jiang_ifng jiang_ifnb jiang_tnfa jiang_ins)
cd <NMFBENCH_ROOT>
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
<PANCANCER_ROOT>/envs/conda/scanpy/bin/python -I cansig_pilot/perturb/g02_perturb_detect.py ${S[$SLURM_ARRAY_TASK_ID]}
