# 用法: Rscript diag_cosmx.R <sample> <version> <seed> <track>
#   track: m1 (簇级粗分 + 全基因), m2 (簇级 + marker), m3 (单细胞粗分 + 全基因), m4 (单细胞 + marker)
# 对该轨道的每个子簇：细胞数、参照构成、前 100 个 marker 与每张 other 池名单的重合数，
# 以及 Astrocyte 和最强 cancer 名单各自重合了哪些基因。
suppressMessages({library(SingleCellExperiment); library(scran); library(CellVoteR)})
args <- commandArgs(trailingOnly = TRUE)
smp <- args[1]; ver <- args[2]; seed <- as.integer(args[3]); track <- args[4]
tag <- paste0("cosmx_", smp, "_", ver, "_s", seed)
setwd("/mnt/scratch/lblv543/cosmx_public")
sink(paste0("diag_", tag, "_", track, ".txt"), split = TRUE)

r <- readRDS(paste0("cv_", tag, "_full.rds")); sce <- r$sce
md <- readRDS(sprintf("cosmx_%s.rds", smp))$meta
md <- as.data.frame(md, stringsAsFactors = FALSE); rownames(md) <- colnames(sce)

col <- c(m1 = "broad_cluster_sub_m1", m2 = "broad_cluster_sub_m2",
         m3 = "broad_enrichment_sub_m3", m4 = "broad_enrichment_sub_m4")[[track]]
cl <- as.character(colData(sce)[[col]])
cat("track", track, "column", col, ":", length(unique(cl)), "clusters\n")
## 名单：用包里经过基因名修正后存下的那份（与运行时一致）
fine <- S4Vectors::metadata(sce)$filtered_fine_markers
if (is.list(fine) && !is.data.frame(fine)) {            # 结构未知时先打印再按情况取
  cat("filtered_fine_markers is a list with names:", paste(names(fine), collapse = " "), "\n")
  str(fine, max.level = 2)
}
# 退路：直接从包里的 panel 取 other 池（cancer + normal）的名单，只保留数据里有的基因
panel <- switch(ver, v1 = marker_panels$GBM$GBM_RNA_reference_panel_v1, base = marker_panels$GBM$gbmap_neftel_reduced)
panel <- as.data.frame(panel); panel <- panel[panel$type == "fine" & panel$category %in% c("cancer", "normal"), ]
panel <- panel[toupper(panel$marker) %in% toupper(rownames(sce)), ]
lists <- split(panel$marker, paste0(panel$category, ":", panel$label))
cat("lists (genes present):\n"); print(sapply(lists, length))
## 重算每个子簇的前 100 个 marker（与包同参数）
mk <- findMarkers(sce, groups = cl, assay.type = "logcounts", test.type = "wilcox",
                  direction = "up", pval.type = "any", min.prop = 0.25)
top100 <- lapply(mk, function(tab) {
  tab <- tab[order(tab$FDR, -tab$summary.AUC), ]
  ok <- rownames(tab)[tab$FDR <= 0.05 & tab$summary.AUC >= 0.6]
  head(c(ok, setdiff(rownames(tab), ok)), 100)
})
## 每簇一行：重合数
ov <- t(sapply(names(top100), function(k) sapply(lists, function(g) sum(g %in% top100[[k]]))))
comp <- t(sapply(names(top100), function(k) {
  t <- sort(table(md$ref_type[cl == k]), decreasing = TRUE)
  c(n = sum(cl == k), top = paste0(names(t)[1:3], " ", t[1:3], collapse = "; "))
}))
cat("\n== overlap of top-100 markers with each list (rows = clusters)\n")
print(cbind(comp, ov), quote = FALSE)
## 对每个簇：Astrocyte 重合的基因，和 cancer 名单里最强那张重合的基因，以及前 20 个 marker
for (k in names(top100)) {
  cat("\n---", k, "| n =", comp[k, "n"], "|", comp[k, "top"], "\n")
  cat("top 20 markers:", paste(head(top100[[k]], 20), collapse = " "), "\n")
  a <- lists[["normal:Astrocyte"]]; cat("Astrocyte hits (", sum(a %in% top100[[k]]), "): ", paste(a[a %in% top100[[k]]], collapse = " "), "\n", sep = "")
  cn <- grep("^cancer:", names(lists), value = TRUE); best <- cn[which.max(ov[k, cn])]
  g <- lists[[best]]; cat("best cancer list ", best, " hits (", sum(g %in% top100[[k]]), "): ", paste(g[g %in% top100[[k]]], collapse = " "), "\n", sep = "")
}
sink()
