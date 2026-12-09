#!/bin/bash
#SBATCH --job-name=cv_rescore
#SBATCH --time=02:00:00
#SBATCH --mem=64G
#SBATCH --cpus-per-task=4
#SBATCH --output=/mnt/scratch/lblv543/cosmx_public/slurm_rescore_%A_%a.out
# 用法: sbatch --array=0-<N-1> --dependency=afterany:<v1 作业号>:<base 作业号> rescore_units.sbatch <seed>
# 对 units_all.txt 每一行跑 rescore_cosmx.R（要求该单位的 v1 和 base 都已跑完）
U=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" /mnt/scratch/lblv543/cosmx_public/units_all.txt)
module load miniforge/24.7.1
eval "$(conda shell.bash hook)"
conda activate cellvoter
cd /mnt/scratch/lblv543/cosmx_public
Rscript rescore_cosmx.R "$U" "$1"
