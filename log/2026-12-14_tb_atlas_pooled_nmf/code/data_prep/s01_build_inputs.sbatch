#!/bin/bash -l
#SBATCH --job-name=tb_inputs
#SBATCH --partition=regular
#SBATCH --cpus-per-task=2
#SBATCH --time=12:00:00
#SBATCH --output=<NMFBENCH_ROOT>/tb_atlas/logs/prep/%x-%A_%a.out
# 构建全量 T/NK（数组 1）和 B/浆细胞（数组 2）的统一输入。内存按提交时 --mem 指定。
# 变体：提交时 --export=ALL,VARIANT=g30 则构建 *_g30 场景（12-13）。
# VARIANT=dev：只用开发来源（12-14）；VARIANT=g30s：g30 的细胞和候选基因 + CanSig 的 HVG 规则（12-14）。
COMP=$( [ "$SLURM_ARRAY_TASK_ID" = 1 ] && echo TNK || echo BPlasma )
<PANCANCER_ROOT>/envs/bin/nmf_py-python -I <NMFBENCH_ROOT>/tb_atlas/data_prep/s01_build_inputs.py $COMP ${VARIANT:-}
