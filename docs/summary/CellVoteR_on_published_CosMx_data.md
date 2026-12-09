# CellVoteR on the published CosMx glioblastoma data

Reference marker panel v1 with the same-category tie step, applied to the eight 6K-panel samples of Migliozzi et al. (Cancer Cell 2025) and compared with the paper's own cell annotation. The first two pages are the summary; the appendix has the per-sample tables and the diagnostics behind each statement.

## 1. What was done

All eight samples run on the 6K panel were processed (um08 to um15, 2.43 million cells; the eight 1K-panel samples were excluded because the panel covers too few of the marker genes, Appendix D). The comparison plan, including what counts as agreement, was written before any run. Three versions were compared under identical settings: the reference panel v1 with the tie step (the version in the package since 30 November), the previous built-in panel (Neftel reduced), and the Nomura panel that the group uses on CosMx. One diagnostic version was added after the first results, v1 with only its AC list replaced by the Neftel AC list.

The paper's labels serve as the reference, not as truth: they come from RNA-inferred copy number and marker scoring on the same targeted panel, so disagreement does not say which side is right. All numbers below are agreement with the published annotation.

## 2. Result

The reference panel does not reproduce the paper's malignant calls, and it does reproduce the paper's normal brain cells. The other two panels do the opposite.

| Median over 8 samples | v1 + tie step | Neftel reduced | Nomura |
|---|---|---|---|
| Reference malignant cells called cancer | **0.18** | 0.66 | 0.80 |
| Cells called cancer that are reference malignant | 0.99 | 0.95 | 0.93 |
| Reference non-malignant cells called cancer | **0.006** | 0.11 | 0.27 |

In the four samples with substantial normal brain (um08, um09, um10, um13; 1,800 to 14,000 astrocytes each), v1 calls at most 0.8% of astrocytes and 0.7% of neurons malignant. Neftel reduced loses the normal OPCs (71% to 75% called malignant in two samples); Nomura loses the neurons (86% to 96% called malignant, mostly as NRGN) and the OPCs (75% to 91%). The malignant cells that v1 misses are called Astrocyte (median 51% of reference malignant cells; range 21% to 89%). Immune cell typing fails under all three panels: T cells, monocytes, dendritic cells and neutrophils are essentially never named in seven of the eight samples. Per-sample numbers are in Appendix A and B.

Against the pre-registered criteria (90% of reference malignant called cancer, 10% or less of non-malignant called cancer, 70% of each immune and vascular type on its own label), v1 passes the non-malignant criterion and fails the other two.

## 3. Why: two separable causes

**The panel.** The AC list in v1 comes from the Nomura programmes and keeps 24 of its genes on the 6K panel; only two of them (GFAP, NEAT1) are detected in more than half of the reference malignant cells, most sit at 10% to 35%. The Neftel AC list keeps 48 genes, 16 of them detected in more than half of malignant cells, 13 of those shared with the Astrocyte list. On nuclear RNA the Nomura-derived AC genes are what separates AC-like tumour cells from normal astrocytes; on the 6K imaging panel they are not measured, so the Astrocyte list wins every AC-like cluster. Replacing only the AC list with the Neftel one raises the malignant median from 0.18 to 0.51 and leaves astrocytes and neurons protected, but it also calls 35% to 52% of immune cells AC (um08) and gives every recovered malignant cell the same AC label, so it recovers malignancy without state. The replacement is a change made on the validation data and is reported only as a diagnostic (Appendix C1).

**The method, independent of the panel.** Four behaviours of CellVoteR on this platform cap what any panel can reach (Appendix C2 to C4):

1. The first-layer gate. PTPRC is detected in 26% to 39% of the reference immune cells, CDH5 and VWF in 13% to 50% of vascular cells. The two cell-level gating tracks place 60% to 79% of immune cells and about half of vascular cells in the "other" pool, where they receive Astrocyte or unknown. The two cluster-level tracks gate them correctly, so the four votes disagree and the cell ends unknown. This is where the immune typing is lost.
2. Within the immune pool, T cells never form a cluster of their own: in every immune sub-cluster they are 12% to 28% of the cells, mixed with myeloid cells, and the top markers of those clusters are myeloid genes. The T cell list itself is fine; in the one sample where a T cell cluster appears (um13) it is named correctly.
3. Scoring. Lists are ranked by Fisher p, which at equal overlap favours the shorter list. Scoring by overlap count instead lets the Neftel panel win nearly all malignant clusters (0.90 to 1.00 on the single-track rescoring) but does nothing for v1, whose AC list has too few hits to begin with.
4. Glial transcripts leak into other cells: GFAP is detected in 94% of reference immune cells, CST3 in 80%, GLUL in 77%. This is why the Neftel AC list captures immune cells, and part of why the immune pool does not separate.

The tie step has no remaining room: every reference malignant cell still unknown after it is a tie across categories. Seeds: v1 is stable on both samples tested; Neftel reduced moves by 0.26 between seeds on um15.

## 4. Options and what I would do

(a) Derive a CosMx-specific panel on these samples. The AC replacement shows the ceiling of that route under the current method: about half of the malignant cells, no state information, immune cells drawn into AC. It would be a second derivation, on labels that are not truth.

(b) Change the first-layer gate and the list scoring in CellVoteR. These are the two behaviours that cap every panel here, and fixing them would also change the GBM-Space results, which would then need re-running. Whether to do this is a decision about the method paper rather than about the panel.

(c) Keep GBM-Space as the validation and present CosMx as a platform transfer test: the normal-side protection transfers, the AC-state calls do not, with the mechanism above.

What I would do: (c) for the paper, written with the numbers in the appendix rather than as a one-line limitation, and the gate and scoring findings passed to the CellVoteR side as the two concrete changes that would make the method usable on imaging panels. I would not derive a CosMx panel from these labels. If a CosMx-usable configuration is wanted sooner, the gate comes before any panel work, and both gate and scoring can be tested on these eight samples within days.

---

## Appendix A. Reference malignant cells called cancer, per sample (with tie step)

| Sample | Cells | Reference malignant share | v1 | v1 with Neftel AC | Neftel reduced | Nomura |
|---|---|---|---|---|---|---|
| um08 | 507,809 | 0.84 | 0.036 | 0.469 | 0.494 | 0.858 |
| um09 | 540,864 | 0.81 | 0.197 | 0.676 | 0.788 | 0.781 |
| um10 | 668,041 | 0.84 | 0.120 | 0.433 | 0.606 | 0.836 |
| um11 | 325,967 | 0.64 | 0.296 | 0.830 | 0.843 | 0.836 |
| um12 | 111,244 | 0.65 | 0.462 | 0.526 | 0.688 | 0.807 |
| um13 | 183,838 | 0.63 | 0.248 | 0.597 | 0.622 | 0.789 |
| um14 | 22,045 | 0.77 | 0.000 | 0.000 | 0.041 | 0.669 |
| um15 | 67,554 | 0.96 | 0.167 | 0.501 | 0.795 | 0.782 |
| Median | | | 0.182 | 0.514 | 0.655 | 0.798 |

Reference non-malignant cells called cancer, per sample:

| Sample | v1 | v1 with Neftel AC | Neftel reduced | Nomura |
|---|---|---|---|---|
| um08 | 0.000 | 0.156 | 0.109 | 0.241 |
| um09 | 0.002 | 0.043 | 0.077 | 0.239 |
| um10 | 0.001 | 0.086 | 0.107 | 0.380 |
| um11 | 0.063 | 0.244 | 0.280 | 0.200 |
| um12 | 0.012 | 0.080 | 0.088 | 0.085 |
| um13 | 0.011 | 0.020 | 0.130 | 0.408 |
| um14 | 0.000 | 0.000 | 0.024 | 0.793 |
| um15 | 0.036 | 0.249 | 0.338 | 0.304 |
| Median | 0.006 | 0.083 | 0.108 | 0.272 |

Cells called cancer that are reference malignant: v1 0.89 to 1.00 (um14 has no cancer calls), v1 with Neftel AC 0.86 to 0.99, Neftel reduced 0.84 to 0.98, Nomura 0.73 to 0.98. Reference malignant cells called Astrocyte under v1: um08 0.71, um09 0.55, um10 0.66, um11 0.46, um12 0.34, um13 0.39, um14 0.89, um15 0.21.

Samples above 150,000 cells were run in contiguous blocks of about 100,000 cells by field of view (um08 six blocks, um09 six, um10 seven, um11 four, um13 two), each block clustered on its own; per-cell results were merged back to the sample before any number was computed.

## Appendix B. Normal brain cells called cancer, four samples with substantial normal brain (with tie step)

| Sample | Type | Cells | v1 | v1 with Neftel AC | Neftel reduced | Nomura |
|---|---|---|---|---|---|---|
| um08 | astrocytes | 1,766 | 0.000 | 0.001 | 0.000 | 0.456 |
| um09 | astrocytes | 4,779 | 0.000 | 0.026 | 0.096 | 0.186 |
| um10 | astrocytes | 13,965 | 0.000 | 0.006 | 0.009 | 0.191 |
| um13 | astrocytes | 8,603 | 0.008 | 0.009 | 0.011 | 0.464 |
| um08 | neurons | 641 | 0.002 | 0.059 | 0.047 | 0.860 |
| um09 | neurons | 11,451 | 0.001 | 0.016 | 0.025 | 0.955 |
| um10 | neurons | 5,870 | 0.001 | 0.033 | 0.197 | 0.895 |
| um13 | neurons | 8,377 | 0.007 | 0.010 | 0.011 | 0.865 |
| um08 | OPC | 65 | 0.015 | 0.092 | 0.046 | 0.892 |
| um09 | OPC | 4,418 | 0.000 | 0.020 | 0.750 | 0.914 |
| um10 | OPC | 2,006 | 0.000 | 0.205 | 0.286 | 0.748 |
| um13 | OPC | 3,054 | 0.043 | 0.117 | 0.711 | 0.837 |
| um08 | oligodendrocytes | 11,696 | 0.000 | 0.009 | 0.009 | 0.533 |
| um09 | oligodendrocytes | 7,809 | 0.008 | 0.034 | 0.046 | 0.187 |
| um10 | oligodendrocytes | 11,436 | 0.001 | 0.029 | 0.065 | 0.467 |
| um13 | oligodendrocytes | 15,657 | 0.014 | 0.018 | 0.020 | 0.294 |

Under v1 the astrocytes are named Astrocyte (69% to 93%), the neurons Neuron (47% to 77%), the oligodendrocytes Oligodendrocyte (44% to 87%); the OPCs reach the OPC normal label only in um13 (52%). The other four samples hold 90 to 301 astrocytes each and are not read for this question; in two of them (um11, um15) every panel except v1 calls most normal brain cells malignant.

Second-layer agreement for v1 on the immune and vascular types (share of reference cells landing on the matching label, median over 8 samples): vasculature 0.65, oligodendrocytes 0.59, Microglia 0.13, Macrophage 0.14, T cells 0.00, monocytes, dendritic cells and neutrophils 0.00.

## Appendix C. Diagnostics

**C1. The AC lists on the 6K panel.** Detection rate = share of cells with at least one count, weighted over the eight samples.

| List | Genes on 6K | Median detection in reference malignant cells | Median detection in reference astrocytes | Genes detected in more than half of malignant cells |
|---|---|---|---|---|
| AC in v1 (Nomura-derived) | 24 | 0.17 | 0.26 | 2 (GFAP, NEAT1) |
| AC in Neftel reduced | 48 | 0.29 | 0.38 | 16 |
| Astrocyte in v1 | 35 | 0.37 | 0.60 | 9 |

The two AC lists share one gene (GFAP). Of the 16 well-detected Neftel AC genes, 13 are also in the Astrocyte list (GFAP, CLU, CST3, SPARCL1, SLC1A3, AQP4, GPM6B, MT3 and others, detected in 83% to 97% of astrocytes); the rest are glioma genes detected more in malignant cells than in astrocytes (SPARC 0.64 vs 0.45, FABP7 0.62 vs 0.42, PTPRZ1 0.59 vs 0.52, MIF 0.55 vs 0.37). The v1 AC genes that separate AC-like cells from astrocytes on nuclear RNA (GLIS3, LRIG1, TNC, SLC4A4, SORBS1, DCLK1, LIFR) are detected in 10% to 36% of malignant cells here.

With the AC list replaced (um08, six blocks merged): reference malignant cells called cancer rise from 0.036 to 0.469, almost all as AC (PPR 95,145, GPM 47,218, NEU 24,544, MTC 17,468; GPM also 12,255 Hypoxia); immune cells called cancer: neutrophils 0.52, monocytes 0.51, dendritic cells 0.50, T cells 0.40, macrophages 0.39, microglia 0.35, all as AC; vascular 0.008, oligodendrocytes 0.009, astrocytes 0.001.

**C2. Scoring.** Re-scoring the existing clusters of the two full-transcriptome tracks (no re-clustering) with the package's Fisher ranking against overlap count, share of cells in malignant-majority clusters won by a cancer label, median over samples: v1 lists 0.25 under both; Neftel reduced lists 0.90 (Fisher) against 1.00 (count). On um14 the Neftel lists go from 0.15 to 0.65 by count alone. Removing "ubiquitous markers" (genes in the top 100 of at least half of all clusters, mostly COX1, COX2, UBB, TMSB4X and ribosomal genes) adds 0.13 to v1 on median but is inconsistent across samples.

**C3. First-layer gate.** Detection of the gate genes in the reference groups: PTPRC in immune cells 0.26 to 0.39 (0.13 to 0.16 in um14 and um15), in malignant cells 0.06 to 0.11; by immune type over um08, um09, um11 and um13 (186,000 cells) it is flat: T cells 0.33, microglia 0.36, macrophages 0.27, monocytes 0.25, dendritic cells 0.26, neutrophils 0.26; CDH5 in vascular cells 0.13 to 0.19; VWF 0.29 to 0.50. Share of reference immune cells placed in the "other" pool: cluster-level tracks 0.01 to 0.38, cell-level tracks 0.60 to 0.79. Share of reference malignant cells placed in the immune pool: cluster-level 0.001 to 0.055, cell-level 0.055 to 0.102. Reference malignant cells still unknown after the tie step (1,600 to 53,400 per sample) are all ties between two or more categories; none is a same-category tie and none carries an unknown vote.

**C4. T cells in the immune pool (cluster-level track).** Share of reference T cells reaching the immune pool: um08 0.58, um09 0.89, um11 0.68. Within the pool, no immune sub-cluster has T cells above 28% (74 clusters over the three samples); the clusters with most T cells are named Macrophage or Microglia and their top 20 markers are CD74, SPP1, C1QC, APOE, LAPTM5, HLA-DR genes, with GFAP, MBP, CLU, GLUL among them. Glial transcript detection in reference immune cells: GFAP 0.945, CST3 0.795, GLUL 0.769, CLU 0.574.

**C5. Seeds.** Second seed on um14 and um15: v1 differs by at most 0.01 on all three first-layer numbers; Neftel reduced differs by 0.027 on um14 and by 0.26 on um15 (0.795 vs 0.538 reference malignant called cancer).

## Appendix D. Scope and limitations

1. The reference labels are the paper's: malignant versus non-malignant from Louvain clustering, SCEVAN copy number inferred from the targeted RNA panel, and known markers; malignant state from ssGSEA scoring of the four Garofano states. They are not DNA truth; all numbers are agreement with that annotation.
2. The non-malignant type labels in the paper also rest on marker genes, so the second layer is not an independent test.
3. The eight 1K-panel samples were excluded: v1 keeps 222 of its 1,028 genes on that panel, and the malignant lists keep 1 to 8 genes each.
4. On 6K, v1 keeps 660 of 1,028 genes; the Cilia list keeps 5 of 50 and is effectively absent; there is no neutrophil list.
5. Samples above 150,000 cells were clustered in blocks (Appendix A), which affects clustering.
6. The malignant state layer (paper's four states against v1's nine) was tabulated but is not reported here, since under v1 too few malignant cells receive a state to read it.
7. One seed throughout; a second seed on two samples only (C5).
8. All runs use the package defaults (gate threshold 0.25, default clustering), the released CellVoteR with the tie step, and the same gene-name correction for every panel.
