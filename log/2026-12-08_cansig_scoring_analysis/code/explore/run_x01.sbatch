#!/bin/bash -l
#SBATCH --partition=regular
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --output=<NMFBENCH_ROOT>/cansig_pilot/logs/analysis/%x-%A_%a.out
# 探索实验 x01：第 $SLURM_ARRAY_TASK_ID 个场景（顺序见下）
S=(neftel_smartseq2_brain neftel_10x_brain yuan_brain couturier_brain wang_brain kim_lung bischoff_lung laughney_lung ji_skin wu_breast)
cd <NMFBENCH_ROOT>
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4
<PANCANCER_ROOT>/envs/conda/nmf_py/bin/python -I cansig_pilot/explore/x01_per_patient_metaprograms.py ${S[$SLURM_ARRAY_TASK_ID]}
