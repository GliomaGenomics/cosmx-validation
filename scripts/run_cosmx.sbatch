#!/bin/bash
#SBATCH --job-name=cv_cosmx
#SBATCH --time=06:00:00
#SBATCH --mem=64G
#SBATCH --cpus-per-task=4
#SBATCH --output=/mnt/scratch/lblv543/cosmx_public/slurm_%A_%a.out
# 用法: sbatch --array=<下标> run_cosmx.sbatch <version> <seed>
# 数组下标 0-7 对应 um08 ... um15；先用 --array=6（um14）测；大样本 um08-um10 另加 --mem=256G --time=24:00:00
SAMPLES=(um08 um09 um10 um11 um12 um13 um14 um15)
S=${SAMPLES[$SLURM_ARRAY_TASK_ID]}
module load miniforge/24.7.1
eval "$(conda shell.bash hook)"
conda activate cellvoter
cd /mnt/scratch/lblv543/cosmx_public
Rscript run_cosmx.R "$S" "$1" "$2"
