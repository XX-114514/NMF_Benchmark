#!/bin/bash -l
#SBATCH -J ext_g3prep
#SBATCH -p regular
#SBATCH --cpus-per-task=2
#SBATCH --mem=120G
#SBATCH --time=04:00:00
#SBATCH --array=1-15
#SBATCH -o <NMFBENCH_ROOT>/ext_pilot/logs/prep/g3_%a.log
# g3_prepare.sbatch —— 扰动类数据集的预处理。每个数组任务处理 data_prep/g3_scenarios.tsv 的一行
# （场景名、单样本还是多样本、Jiang 的通路名）。多样本场景另外导出 GeneNMF 的输入。
set -euo pipefail
B=<NMFBENCH_ROOT>; E=$B/ext_pilot
IFS=$'\t' read -r SC KIND JP < <(sed -n "${SLURM_ARRAY_TASK_ID}p" $E/data_prep/g3_scenarios.tsv)
T=${TMPDIR:-/tmp}/ext_g3_$SLURM_JOB_ID; mkdir -p "$T"
module load apptainer/1.4.1
IMG=$B/../pancancer/envs/images/scrna_r_full.sif
run() { apptainer exec --bind <STORAGE_ROOT>,/tmp --env PYTHONDONTWRITEBYTECODE=1,NUMBA_CACHE_DIR=$T/numba,MPLCONFIGDIR=$T/mpl $IMG /opt/envs/nmf_py/bin/python -I "$@"; }
cd $E/data_prep
[ "$JP" = "-" ] || apptainer exec --bind <STORAGE_ROOT>,/tmp $IMG /opt/envs/scrna_r_full/bin/Rscript g3_jiang_export.R "$JP"
run g3_build.py "$SC"
run e02_make_inputs.py "$SC" all
[ "$KIND" = "single" ] || run e02c_export_for_genenmf.py "$SC"
echo "[完成] $SC"
