#!/bin/bash
#SBATCH --job-name=cosmx_prep
#SBATCH --time=03:00:00
#SBATCH --mem=192G
#SBATCH --cpus-per-task=2
#SBATCH --output=/mnt/scratch/lblv543/cosmx_public/slurm_prep_%A_%a.out
# 用法: sbatch --array=0-5 prep_all.sbatch
# 下标 0-5 = UM08 UM09 UM10 UM11 UM13 UM15（UM12、UM14 已经做过）
SAMPLES=(UM08 UM09 UM10 UM11 UM13 UM15)
S=${SAMPLES[$SLURM_ARRAY_TASK_ID]}
module load miniforge/24.7.1
eval "$(conda shell.bash hook)"
conda activate cellvoter
cd /mnt/scratch/lblv543/cosmx_public
# 子包还没解压就先解压（子包都小于 4 GB，普通 unzip 可以）
if [ ! -d "$S" ]; then mkdir -p "$S" && unzip -q "data_deposit_cosmx_paper/$S.zip" -d "$S"; fi
Rscript prep_chunks.R "$S"
