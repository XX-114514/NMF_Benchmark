#!/bin/bash -l
#SBATCH --job-name=g04_known
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=12:00:00
#SBATCH --output=<NMFBENCH_ROOT>/cansig_pilot/logs/analysis/%x-%A_%a.out
# 已知程序评价 g04：第 $SLURM_ARRAY_TASK_ID 个场景（Adamson、Jiang 胰岛素、组合扰动场景还没有定义已知程序，不在表里）
S=(frangieh_ifng cook_a549 cook_du145 cook_mcf7 cook_ovca420 sciplex2_a549 mixseq_pool24 jiang_ifng jiang_ifnb jiang_tnfa jiang_tgfb)
cd <NMFBENCH_ROOT>
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
<PANCANCER_ROOT>/envs/conda/scanpy/bin/python -I cansig_pilot/perturb/g04_known_program.py ${S[$SLURM_ARRAY_TASK_ID]}
