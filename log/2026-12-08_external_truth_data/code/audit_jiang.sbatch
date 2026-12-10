#!/bin/bash -l
#SBATCH -J extaudit-jiang
#SBATCH -p regular
#SBATCH --cpus-per-task=2
#SBATCH --mem=120G
#SBATCH --time=03:00:00
#SBATCH --array=1-6
#SBATCH -o <NMFBENCH_ROOT>/logs/ext_data/audit/jiang_%a.slurm.log
R=<NMFBENCH_ROOT>
IMG=<PANCANCER_ROOT>/envs/images/scrna_r_full.sif
D=$R/data/external/perturb_g3/jiang2025_pathway_zenodo14518762
f=$(ls $D/*Seurat*.rds | sed -n ${SLURM_ARRAY_TASK_ID}p)
module load apptainer/1.4.1
apptainer exec --bind /vast,/tmp $IMG /opt/envs/scrna_r_full/bin/Rscript $R/code/ext_data/audit_jiang.R $f $R/logs/ext_data/audit/jiang_$(basename $f .rds).txt
