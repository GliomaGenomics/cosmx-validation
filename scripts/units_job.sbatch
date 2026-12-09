#!/bin/bash
#SBATCH --job-name=cosmx_job
#SBATCH --time=04:00:00
#SBATCH --mem=64G
#SBATCH --cpus-per-task=4
#SBATCH --output=/mnt/scratch/lblv543/cosmx_public/slurm_job_%A_%a.out
# 用法: sbatch --array=0-<N-1> [--mem=... --time=...] units_job.sbatch <单位列表文件> <R 脚本> [参数2] [参数3]
# 第 i 个任务对列表文件第 i+1 行的单位跑: Rscript <R 脚本> <单位> [参数2] [参数3]
U=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "/mnt/scratch/lblv543/cosmx_public/$1")
module load miniforge/24.7.1
eval "$(conda shell.bash hook)"
conda activate cellvoter
cd /mnt/scratch/lblv543/cosmx_public
Rscript "$2" "$U" $3 $4
