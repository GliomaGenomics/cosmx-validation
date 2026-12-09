# 用法: Rscript diag_ac.R <sample>
# 方案第 12 节 12.2：两张 AC 名单（v1 的，源自 Nomura；Neftel reduced 的）和 Astrocyte 名单的每个基因，
# 在参照恶性细胞（按状态）、参照 astrocytes、免疫、少突里的检出率（count > 0）和平均计数。
# 切块的样本按块累加。输出 acgenes_<sample>.csv，每基因一行。
suppressMessages({library(Matrix); library(CellVoteR)})
args <- commandArgs(trailingOnly = TRUE); s <- args[1]
setwd("/mnt/scratch/lblv543/cosmx_public"); source("cosmx_common.R")
uf <- sprintf("units_%s.txt", s); units <- if (file.exists(uf)) readLines(uf) else s
cat("sample", s, "units", paste(units, collapse = " "), "\n")

g0 <- rownames(readRDS(sprintf("cosmx_%s.rds", units[1]))$counts)
v1 <- panel_lists(marker_panels$GBM$GBM_RNA_reference_panel_v1, g0, c("cancer", "normal"))
ba <- panel_lists(marker_panels$GBM$gbmap_neftel_reduced, g0, c("cancer", "normal"))
sets <- list(AC_v1_nomura = v1$lists$AC, AC_neftel = ba$lists$AC, Astrocyte_v1 = v1$lists$Astrocyte,
             Astrocyte_neftel = ba$lists$Astrocyte)
gg <- unique(unlist(sets))
groups <- c("malignant", "GPM", "PPR", "MTC", "NEU", "astrocytes", "oligodendrocyte", "neurons", "OPC", "immune")
immune_types <- c("Tcells", "Microglia", "Macrophage", "Monocyte", "cDC", "Neutrophil")

det <- matrix(0, length(gg), length(groups), dimnames = list(gg, groups))
sumc <- det; ncell <- setNames(numeric(length(groups)), groups)
for (u in units) {
  obj <- readRDS(sprintf("cosmx_%s.rds", u)); m <- obj$counts[gg, , drop = FALSE]
  md <- as.data.frame(obj$meta, stringsAsFactors = FALSE)
  for (k in groups) {
    i <- switch(k, malignant = md$ref_malignant == "malignant", immune = md$ref_type %in% immune_types,
                md$ref_type == k)
    if (sum(i) == 0) next
    det[, k] <- det[, k] + Matrix::rowSums(m[, i, drop = FALSE] > 0)
    sumc[, k] <- sumc[, k] + Matrix::rowSums(m[, i, drop = FALSE])
    ncell[k] <- ncell[k] + sum(i)
  }
  cat(u, "done\n")
}
out <- data.frame(sample = s, gene = gg,
  in_AC_v1 = gg %in% sets$AC_v1_nomura, in_AC_neftel = gg %in% sets$AC_neftel,
  in_Astro_v1 = gg %in% sets$Astrocyte_v1, in_Astro_neftel = gg %in% sets$Astrocyte_neftel)
for (k in groups) { out[[paste0("det_", k)]] <- round(det[, k] / ncell[k], 3); out[[paste0("mean_", k)]] <- round(sumc[, k] / ncell[k], 3) }
out$n_cells_malignant <- ncell["malignant"]; out$n_cells_astrocytes <- ncell["astrocytes"]
write.csv(out, sprintf("acgenes_%s.csv", s), row.names = FALSE)
cat("\n===== median detection per list (this sample)\n")
for (nm in names(sets)) { i <- out$gene %in% sets[[nm]]
  cat(sprintf("%-18s n=%2d  malignant %.2f  astrocytes %.2f  immune %.2f\n", nm, sum(i),
      median(out$det_malignant[i]), median(out$det_astrocytes[i]), median(out$det_immune[i]))) }
