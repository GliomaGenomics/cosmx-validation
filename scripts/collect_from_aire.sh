#!/bin/bash
# 用法（在 AIRE 登录节点）: bash collect_from_aire.sh <目标目录>
# 把 $SCRATCH/cosmx_public 里的脚本（不含数据和输出）复制到仓库的 scripts/ 目录。少一个就报出来。
set -e
DST="$1"; SRC=/mnt/scratch/lblv543/cosmx_public
mkdir -p "$DST/scripts"
FILES="prep_cosmx.R prep_chunks.R run_cosmx.R run_cosmx.sbatch cosmx_common.R rescore_cosmx.R diag_cosmx.R diag_naming.R diag_pools.R diag_ac.R summarise_cosmx.R summarise_diag.R xtab_sum.R prep_all.sbatch run_units.sbatch rescore_units.sbatch units_job.sbatch submit_runs.sbatch submit_diag.sh summarise.sbatch patch_v1ac.py"
for f in $FILES; do
  if [ -f "$SRC/$f" ]; then cp "$SRC/$f" "$DST/scripts/"; else echo "MISSING: $f"; fi
done
# 切块划分表和单位列表很小，是复现所需，一并带上
for f in "$SRC"/chunks_um*.csv "$SRC"/units_*.txt; do [ -f "$f" ] && cp "$f" "$DST/scripts/"; done
# GBM-Space 那边被 run_cosmx.R source 的公用函数
[ -f /mnt/scratch/lblv543/cellvoter/cv_functions.R ] && cp /mnt/scratch/lblv543/cellvoter/cv_functions.R "$DST/scripts/" || echo "MISSING: cv_functions.R"
echo "copied to $DST/scripts:"; ls "$DST/scripts"
