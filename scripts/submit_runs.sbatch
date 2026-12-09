#!/bin/bash
#SBATCH --job-name=cosmx_submit
#SBATCH --time=00:10:00
#SBATCH --mem=1G
#SBATCH --output=/mnt/scratch/lblv543/cosmx_public/slurm_submit_%j.out
# 用法: sbatch --dependency=afterok:<prep 作业号> submit_runs.sbatch
# 准备全部成功后自动运行：拼出 units_all.txt，提交三个版本、重新打分（等 v1 和 base）、汇总（等全部）
set -e
cd /mnt/scratch/lblv543/cosmx_public
for s in um08 um09 um10 um11 um13 um15; do test -s units_$s.txt || { echo "missing units_$s.txt"; exit 1; }; done
cat units_um08.txt units_um09.txt units_um10.txt units_um11.txt units_um13.txt units_um15.txt > units_all.txt
N=$(wc -l < units_all.txt); echo "units: $N"; cat units_all.txt
J1=$(sbatch --parsable --array=0-$((N-1)) run_units.sbatch v1 1)
J2=$(sbatch --parsable --array=0-$((N-1)) run_units.sbatch base 1)
J3=$(sbatch --parsable --array=0-$((N-1)) run_units.sbatch nomura 1)
J4=$(sbatch --parsable --array=0-$((N-1)) --dependency=afterany:$J1:$J2 rescore_units.sbatch 1)
J5=$(sbatch --parsable --dependency=afterany:$J3:$J4 summarise.sbatch 1)
echo "v1 $J1 | base $J2 | nomura $J3 | rescore $J4 | summary $J5"
