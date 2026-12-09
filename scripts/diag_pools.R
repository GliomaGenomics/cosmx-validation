# 用法: Rscript diag_pools.R <unit> <seed>
# 方案第 12 节 12.4：第一层粗分的串扰。用 v1 那次运行。
#  (1) 四条轨道上，参照恶性细胞落在 immune / vasculature 池的比例；参照免疫、血管细胞落在 other 池的比例
#  (2) PTPRC、CDH5、VWF 在参照恶性 / 免疫 / 血管细胞里的检出率
#  (3) 带规则后仍是 unknown 的参照恶性细胞：四票跨了几个大类
# 输出 pools_<unit>_s<seed>.csv（每轨道一行）、spill_<unit>_s<seed>.csv（基因 × 组）、unknown_<unit>_s<seed>.csv、pools_<unit>_s<seed>.log
suppressMessages({library(SingleCellExperiment); library(CellVoteR)})
args <- commandArgs(trailingOnly = TRUE); u <- args[1]; seed <- as.integer(args[2])
setwd("/mnt/scratch/lblv543/cosmx_public"); source("cosmx_common.R")
stem <- sprintf("pools_%s_s%d", u, seed); sink(paste0(stem, ".log"), split = TRUE)
cat("START", format(Sys.time()), u, seed, "\n")

r <- readRDS(sprintf("cv_cosmx_%s_v1_s%d_full.rds", u, seed)); sce <- r$sce
obj <- readRDS(sprintf("cosmx_%s.rds", u)); md <- as.data.frame(obj$meta, stringsAsFactors = FALSE)
stopifnot(nrow(md) == ncol(sce), all(md$Cell_ID == colnames(sce)))
genes <- rownames(sce)
V1 <- panel_lists(marker_panels$GBM$GBM_RNA_reference_panel_v1, genes)
immune_types <- c("Tcells", "Microglia", "Macrophage", "Monocyte", "cDC", "Neutrophil")
grp <- ifelse(md$ref_malignant == "malignant", "malignant",
       ifelse(md$ref_type %in% immune_types, "immune",
       ifelse(md$ref_type == "vasculature", "vasculature", "brain_normal")))

## (1) 池子归属
prow <- list()
for (t in names(TRACK_COL)) {
  col <- TRACK_COL[[t]]
  if (!col %in% colnames(colData(sce))) { cat(t, ": column", col, "not found, skipped\n"); next }
  cl <- as.character(colData(sce)[[col]])
  pool <- cluster_pool(r$full_output[[TRACK_METHOD[[t]]]]$scores, V1$cat)
  pc <- unname(pool[cl]); pc[is.na(pc)] <- "unassigned"
  tab <- table(grp, pc); print(t); print(tab)
  f <- function(g, p) if (g %in% rownames(tab) && p %in% colnames(tab)) tab[g, p] / sum(tab[g, ]) else NA
  prow[[t]] <- data.frame(unit = u, track = t,
    n_mal = sum(grp == "malignant"),
    mal_in_immune = round(f("malignant", "immune"), 3), mal_in_vasc = round(f("malignant", "vasculature"), 3),
    mal_in_other = round(f("malignant", "other"), 3),
    immune_in_other = round(f("immune", "other"), 3), immune_in_immune = round(f("immune", "immune"), 3),
    vasc_in_other = round(f("vasculature", "other"), 3), vasc_in_vasc = round(f("vasculature", "vasculature"), 3),
    brain_in_immune = round(f("brain_normal", "immune"), 3), brain_in_vasc = round(f("brain_normal", "vasculature"), 3))
}
pools <- do.call(rbind, prow); write.csv(pools, paste0(stem, ".csv"), row.names = FALSE); print(pools, row.names = FALSE)

## (2) 门控基因检出率
cnt <- obj$counts; gg <- intersect(c("PTPRC", "CDH5", "VWF"), rownames(cnt))
sp <- do.call(rbind, lapply(gg, function(g) {
  x <- cnt[g, ]
  do.call(rbind, lapply(c("malignant", "immune", "vasculature", "brain_normal"), function(k) {
    i <- grp == k
    data.frame(unit = u, gene = g, group = k, n = sum(i),
               detected = round(mean(x[i] > 0), 3), mean_count = round(mean(x[i]), 3),
               ge2 = round(mean(x[i] >= 2), 3))
  }))
}))
write.csv(sp, sprintf("spill_%s_s%d.csv", u, seed), row.names = FALSE); print(sp, row.names = FALSE)

## (3) 带规则后仍 unknown 的参照恶性细胞，四票的大类
o <- read.csv(sprintf("cv_cosmx_%s_v1_s%d.csv", u, seed), stringsAsFactors = FALSE)
stopifnot(all(o$cell == md$Cell_ID))
cat_of <- function(l) { l <- as.character(l); x <- unname(V1$cat[l]); x[l %in% c("unknown", "", NA)] <- "unknown"; x[is.na(x)] <- "unknown"; x }
votes <- sapply(paste0("method_", 1:4), function(m) cat_of(o[[m]]))
mal_unk <- grp == "malignant" & o$label_tie == "unknown"
ncat <- apply(votes[mal_unk, , drop = FALSE], 1, function(v) length(unique(v[v != "unknown"])))
has_unk <- apply(votes[mal_unk, , drop = FALSE], 1, function(v) any(v == "unknown"))
pair <- apply(votes[mal_unk, , drop = FALSE], 1, function(v) paste(sort(unique(v[v != "unknown"])), collapse = "+"))
pt <- sort(table(pair), decreasing = TRUE)
unk <- data.frame(unit = u, n_mal = sum(grp == "malignant"), n_mal_unknown = sum(mal_unk),
  one_category = sum(ncat == 1), two_or_more = sum(ncat >= 2), with_unknown_vote = sum(has_unk),
  top_pairs = paste0(names(pt)[1:min(4, length(pt))], " ", pt[1:min(4, length(pt))], collapse = "; "))
write.csv(unk, sprintf("unknown_%s_s%d.csv", u, seed), row.names = FALSE); print(unk, row.names = FALSE)
cat("END", format(Sys.time()), "\n"); sink()
