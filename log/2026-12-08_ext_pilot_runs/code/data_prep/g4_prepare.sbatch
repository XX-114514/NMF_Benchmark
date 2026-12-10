#!/bin/bash -l
#SBATCH -J ext_g4prep
#SBATCH -p regular
#SBATCH --cpus-per-task=2
#SBATCH --mem=48G
#SBATCH --time=04:00:00
#SBATCH --array=1-7
#SBATCH -o <NMFBENCH_ROOT>/ext_pilot/logs/prep/g4_%a.log
# g4_prepare.sbatch —— 文献签名类数据集的预处理：解压 3CA 压缩包（到节点本地临时目录）→ h5ad → CanSig 预处理 → 统一输入。
# 每个数组任务处理 data_prep/g4_datasets.tsv 的一行（3CA 包名、h5ad 前缀、场景名）。
set -euo pipefail
B=<NMFBENCH_ROOT>; E=$B/ext_pilot
IFS=$'\t' read -r PKG PREFIX SCENARIOS < <(sed -n "${SLURM_ARRAY_TASK_ID}p" $E/data_prep/g4_datasets.tsv)
T=${TMPDIR:-/tmp}/ext_g4_$SLURM_JOB_ID; mkdir -p "$T"
tar -xzf $B/data/external/literature_g4/3ca_tar/Data_$PKG.tar.gz -C "$T"
module load apptainer/1.4.1
run() { apptainer exec --bind <STORAGE_ROOT>,/tmp --env PYTHONDONTWRITEBYTECODE=1,NUMBA_CACHE_DIR=$T/numba,MPLCONFIGDIR=$T/mpl \
          $B/../pancancer/envs/images/scrna_r_full.sif /opt/envs/nmf_py/bin/python -I "$@"; }
cd $E/data_prep
run e00_build_h5ad.py "$T/Data_$PKG" "$PREFIX" $E/data/raw
for sc in ${SCENARIOS//,/ }; do
  run e01_preprocess_g4.py "$sc"
  run e02_make_inputs.py "$sc" g1
  run e02c_export_for_genenmf.py "$sc"
done
find "$T" -type f -delete; echo "[完成] $PKG"
