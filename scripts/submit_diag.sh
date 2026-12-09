#!/bin/bash
# 用法: bash submit_diag.sh   （在登录节点上直接跑，不用 sbatch）
# 方案第 12 节全部作业一次提交：v1ac × 8 样本、三个诊断脚本、种子 2、两个汇总（带依赖，自动等前面的跑完）
set -e
cd /mnt/scratch/lblv543/cosmx_public
python3 patch_v1ac.py
grep -c "v1ac" run_cosmx.R >/dev/null
# 8 个样本的全部单位（um12、um14 整样本，其余按 units_<s>.txt）
: > units_8.txt
for s in um08 um09 um10 um11 um12 um13 um14 um15; do
  if [ -s units_$s.txt ]; then cat units_$s.txt >> units_8.txt; else echo $s >> units_8.txt; fi
done
printf "um08\num09\num10\num11\num12\num13\num14\num15\n" > samples_8.txt
N=$(wc -l < units_8.txt); echo "units: $N"
J_V1AC=$(sbatch --parsable --array=0-$((N-1)) --mem=128G --time=08:00:00 --job-name=cv_v1ac units_job.sbatch units_8.txt run_cosmx.R v1ac 1)
J_NAM=$(sbatch --parsable --array=0-$((N-1)) --mem=64G --time=03:00:00 --job-name=diag_naming units_job.sbatch units_8.txt diag_naming.R 1)
J_POOL=$(sbatch --parsable --array=0-$((N-1)) --mem=48G --time=01:00:00 --job-name=diag_pools units_job.sbatch units_8.txt diag_pools.R 1)
J_AC=$(sbatch --parsable --array=0-7 --mem=64G --time=02:00:00 --job-name=diag_ac units_job.sbatch samples_8.txt diag_ac.R)
J_S2A=$(sbatch --parsable --array=6,7 --mem=128G --time=06:00:00 run_cosmx.sbatch v1 2)
J_S2B=$(sbatch --parsable --array=6,7 --mem=128G --time=06:00:00 run_cosmx.sbatch base 2)
J_SUM1=$(sbatch --parsable --dependency=afterany:$J_NAM:$J_POOL:$J_AC --job-name=diag_summary --mem=16G --time=00:30:00 --wrap="module load miniforge/24.7.1; eval \"\$(conda shell.bash hook)\"; conda activate cellvoter; cd /mnt/scratch/lblv543/cosmx_public; Rscript summarise_diag.R 1")
J_SUM2=$(sbatch --parsable --dependency=afterany:$J_V1AC --job-name=v1ac_summary --mem=64G --time=01:00:00 --wrap="module load miniforge/24.7.1; eval \"\$(conda shell.bash hook)\"; conda activate cellvoter; cd /mnt/scratch/lblv543/cosmx_public; Rscript summarise_cosmx.R 1 v1,v1ac,base,nomura")
echo "v1ac $J_V1AC | naming $J_NAM | pools $J_POOL | ac $J_AC | seed2 v1 $J_S2A base $J_S2B | diag summary $J_SUM1 | v1ac summary $J_SUM2"
