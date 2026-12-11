#!/bin/bash -l
#SBATCH -J ext_g3prep1
#SBATCH --cpus-per-task=2
#SBATCH --mem=64G
#SBATCH --time=04:00:00
#SBATCH -o <NMFBENCH_ROOT>/ext_pilot/logs/prep/g3_one_%x_%j.log
# g3_prepare_one.sbatch —— 单个单样本扰动场景的预处理（g3_prepare.sbatch 的单场景版，供后加的场景用）。
# 用法：sbatch --export=ALL,SC=<场景名> g3_prepare_one.sbatch
set -euo pipefail
B=<NMFBENCH_ROOT>; E=$B/ext_pilot
T=${TMPDIR:-/tmp}/ext_g3_$SLURM_JOB_ID; mkdir -p "$T"
module load apptainer/1.4.1
IMG=$B/../pancancer/envs/images/scrna_r_full.sif
run() { apptainer exec --bind <STORAGE_ROOT>,/tmp --env PYTHONDONTWRITEBYTECODE=1,NUMBA_CACHE_DIR=$T/numba,MPLCONFIGDIR=$T/mpl $IMG /opt/envs/nmf_py/bin/python -I "$@"; }
cd $E/data_prep
run g3_build.py "$SC"
run e02_make_inputs.py "$SC" all
echo "[完成] $SC"
