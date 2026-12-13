#!/bin/bash -l
#SBATCH --job-name=tb_hvgrules
#SBATCH --partition=regular
#SBATCH --cpus-per-task=4
#SBATCH --time=12:00:00
#SBATCH --output=<NMFBENCH_ROOT>/tb_atlas/logs/prep/%x-%A_%a.out
# 基因空间诊断（12-14）：数组 1 = TNK，2 = BPlasma。内存按提交时 --mem 指定。
COMP=$( [ "$SLURM_ARRAY_TASK_ID" = 1 ] && echo TNK || echo BPlasma )
<PANCANCER_ROOT>/envs/bin/nmf_py-python -I <NMFBENCH_ROOT>/tb_atlas/data_prep/s03_hvg_rules.py $COMP
