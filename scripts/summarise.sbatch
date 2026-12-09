#!/bin/bash
#SBATCH --job-name=cosmx_summary
#SBATCH --time=01:00:00
#SBATCH --mem=64G
#SBATCH --cpus-per-task=1
#SBATCH --output=/mnt/scratch/lblv543/cosmx_public/slurm_summary_%j.out
# 用法: sbatch summarise.sbatch <seed>（submit_runs.sbatch 会自动提交它）
module load miniforge/24.7.1
eval "$(conda shell.bash hook)"
conda activate cellvoter
cd /mnt/scratch/lblv543/cosmx_public
Rscript summarise_cosmx.R "$1"
