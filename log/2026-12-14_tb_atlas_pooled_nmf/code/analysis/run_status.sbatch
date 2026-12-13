#!/bin/bash -l
#SBATCH --job-name=tb_status
#SBATCH --partition=regular
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=<NMFBENCH_ROOT>/tb_atlas/logs/status-%j.out
bash <NMFBENCH_ROOT>/tb_atlas/analysis/run_status.sh
