# CellVoteR on the published CosMx glioblastoma data

Code and documents for applying CellVoteR (reference marker panel v1 with the same-category tie step, and two comparison panels) to the eight 6K-panel samples of Migliozzi et al., Cancer Cell 2025, and comparing the calls with the paper's own annotation. Data and run outputs are not in this repository; they live on AIRE under `/mnt/scratch/lblv543/cosmx_public/`. The comparison plan was written before any run (`docs/plan/`), results are in `docs/findings/`, and the summary sent to the group on 7 December 2026 is in `docs/summary/`.

Author: Qilu Wang, Glioma Genomics group, Leeds Institute of Medical Research.

## Data

- Zenodo record 16876764 (doi 10.5281/zenodo.16876764): `mData_CosMx1k_CosMx6k.RData` (per-cell labels, 2,772,505 cells, 16 samples) and `spatial_transcriptomics.zip` (per-sample `matrix.mtx` as cells by genes, `genes.tsv`, `cells.tsv`, `coordinates.tsv`).
- Only the eight 6K-panel samples (um08 to um15, 6,175 genes) are used. The 1K-panel samples are excluded for panel coverage (plan, section 2).
- The zip is larger than 4 GB; AIRE's `unzip` fails on it, Python's `zipfile` works.

## Environment

AIRE (Leeds HPC). `module load miniforge/24.7.1; conda activate cellvoter` (R 4.4, CellVoteR with the tie step as released on 30 November 2026, scran, Matrix). Batch jobs need `eval "$(conda shell.bash hook)"` before `conda activate`. Panels come from the package (`marker_panels$GBM`): `GBM_RNA_reference_panel_v1`, `gbmap_neftel_reduced`, `nomura`.

## Order of operations

| Step | Script | What it does |
|---|---|---|
| 1 | `prep_cosmx.R <SAMPLE>` or `prep_chunks.R <SAMPLE>` | Reads one sample, transposes the matrix, joins the labels, derives `ref_malignant` and `ref_type`. `prep_chunks.R` splits samples above 150,000 cells into contiguous blocks of about 100,000 cells by field of view (`chunks_<sample>.csv`, `units_<sample>.txt`). `prep_all.sbatch` runs it for the six large samples. |
| 2 | `run_cosmx.R <unit> <version> <seed>` | One CellVoteR run (same `run_cv()` call as the GBM-Space work, from `cv_functions.R`), then the tie step, then the three comparison layers. Versions: `v1`, `base`, `nomura`, `v1ac` (v1 with the Neftel AC list, diagnostic only). Outputs `cv_`, `summ_`, `xtab_type_`, `xtab_state_`, `cov_`, `log_` files per unit. `run_cosmx.sbatch` (one sample by array index), `run_units.sbatch` and `units_job.sbatch` (one unit per array task from a units file), `submit_runs.sbatch` (chains the batch after preparation). `patch_v1ac.py` adds the `v1ac` branch. |
| 3 | `rescore_cosmx.R <unit> <seed>` | Re-scores the existing clusters of the two full-transcriptome tracks under four list variants without re-clustering (plan, section 10.2). `rescore_units.sbatch`. |
| 4 | `diag_cosmx.R`, `diag_naming.R`, `diag_pools.R`, `diag_ac.R` | Diagnostics behind the findings: per-cluster top markers and list overlap; alternative marker selection and scoring; first-layer pool assignment, gate-gene detection and cross-category unknowns; AC-list gene detection rates (plan, section 12). `submit_diag.sh` submits them all. `cosmx_common.R` holds the shared gene-name correction and scoring functions. |
| 5 | `summarise_cosmx.R <seed> [versions]`, `summarise_diag.R <seed>` | Merge chunked units back to samples and produce `all_summary_s<seed>.txt` (layer 1, normal brain cells, layer 2, rescoring, section 5 criteria) and `diag_summary_s<seed>.txt`. `xtab_sum.R <sample> <version>` sums the per-type cross-tables of one sample. |

Gene names are corrected in three steps (exact, case-insensitive, alias table in `cosmx_common.R` and `run_cosmx.R`); genes that cannot be matched are dropped and logged. All runs use the package defaults (gate threshold 0.25, default clustering). Seed 1 throughout; seed 2 on um14 and um15.

## Documents

- `docs/plan/validation-plan-cosmx-migliozzi.md`: the pre-registered plan (sections 1 to 9, written 2 December), with the diagnostics added afterwards as dated sections 10 to 12. Earlier sections were not edited after results were seen.
- `docs/findings/`: results in the order they were obtained, including the corrections of earlier readings (12-03 first run; 12-03 nomura and rescoring with um12; 12-04 all eight samples; 12-04 diagnostics). `worklog-2026-11-26-to-12-07.md` is the working log for the period.
- `docs/summary/CellVoteR_on_published_CosMx_data.pdf`: the two-page summary and appendix sent to the group, with its markdown source.

## Known limits

The paper's labels are the reference, not truth (RNA-inferred copy number and marker scoring on the same targeted panel); every number is agreement with that annotation. Samples above 150,000 cells were clustered in blocks. The malignant-state layer was tabulated but not read. See the plan, section 9, and the summary, Appendix D.
