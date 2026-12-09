#!/bin/bash
#SBATCH --job-name=cv_units
#SBATCH --time=08:00:00
#SBATCH --mem=128G
#SBATCH --cpus-per-task=4
#SBATCH --output=/mnt/scratch/lblv543/cosmx_public/slurm_units_%A_%a.out
# 用法: sbatch --array=0-<N-1> run_units.sbatch <version> <seed>
# 第 i 个任务跑 units_all.txt 的第 i+1 行（一个样本或一块）；每个单位不超过约 10 万细胞，128G 够（um12 11 万细胞用 128G 跑了 61 分钟）
U=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" /mnt/scratch/lblv543/cosmx_public/units_all.txt)
module load miniforge/24.7.1
eval "$(conda shell.bash hook)"
conda activate cellvoter
cd /mnt/scratch/lblv543/cosmx_public
Rscript run_cosmx.R "$U" "$1" "$2"
