# 用法: Rscript prep_chunks.R UM13
# 与 prep_cosmx.R 相同：读一个样本的 mtx + 标签表，对上细胞，派生 ref_malignant / ref_type。
# 不同在最后一步（方案第 11 节）：细胞数 < 150,000 存一个 cosmx_<s>.rds；
# 否则按 FOV 编号把样本切成 ceiling(n / 100,000) 块，每块是连续的 FOV，存 cosmx_<s>_c<k>.rds，
# 块的划分写进 chunks_<s>.csv。每个运行单位（样本或块）写进 units_<s>.txt，一行一个。
suppressPackageStartupMessages(library(Matrix))
args <- commandArgs(trailingOnly = TRUE); S <- args[1]; s <- tolower(S)
setwd("/mnt/scratch/lblv543/cosmx_public")
d <- file.path(S, s)

genes <- readLines(file.path(d, "genes.tsv"))
cells <- readLines(file.path(d, "cells.tsv"))
m <- readMM(file.path(d, "matrix.mtx"))                      # 细胞 × 基因
stopifnot(nrow(m) == length(cells), ncol(m) == length(genes))
m <- t(m); m <- as(m, "CsparseMatrix")                        # 转成 基因 × 细胞
dimnames(m) <- list(genes, cells)
cat(S, ": ", nrow(m), "genes x", ncol(m), "cells, nnz", length(m@x), "\n")

e <- new.env(); load("mData_CosMx1k_CosMx6k.RData", envir = e)
meta <- as.data.frame(e$mData_CosMx1k_CosMx6k, stringsAsFactors = FALSE); rm(e)
meta <- meta[meta$Sample_ID == s, ]
cat("metadata rows for", s, ":", nrow(meta), "\n")

key <- as.character(meta$Cell_ID)
hit <- match(cells, key)
if (mean(!is.na(hit)) < 0.99) hit <- match(sub(paste0("^", s, "_"), "", cells), key)
cat("cells matched:", sum(!is.na(hit)), "/", length(cells), "\n")
stopifnot(mean(!is.na(hit)) > 0.99)
keep <- !is.na(hit)
meta <- meta[hit[keep], ]; m <- m[, keep]; rownames(meta) <- colnames(m)

mal <- c("GPM", "PPR", "MTC", "NEU", "tumor_unclassified")
meta$ref_malignant <- ifelse(meta$cellType %in% mal, "malignant", "non_malignant")
meta$ref_type <- as.character(meta$cellType)
meta$ref_type[meta$ref_type == "neuron"] <- "neurons"
print(table(meta$ref_malignant)); print(sort(table(meta$ref_type), decreasing = TRUE))

n <- ncol(m)
if (n < 150000) {
  saveRDS(list(counts = m, meta = meta), sprintf("cosmx_%s.rds", s))
  writeLines(s, sprintf("units_%s.txt", s))
  cat("saved cosmx_", s, ".rds (one unit)\n", sep = "")
} else {
  fov <- suppressWarnings(as.numeric(gsub("[^0-9]", "", as.character(meta$FOV_ID))))
  stopifnot(!anyNA(fov))
  tab <- table(fov); f <- as.numeric(names(tab)); cnt <- as.numeric(tab)
  o <- order(f); f <- f[o]; cnt <- cnt[o]
  k <- ceiling(n / 100000)
  mid <- cumsum(cnt) - cnt / 2                                 # 每个 FOV 的中点落在第几份
  ch <- pmin(k, floor(mid / (n / k)) + 1)
  chunk_of <- ch[match(fov, f)]
  info <- do.call(rbind, lapply(seq_len(k), function(j) {
    data.frame(sample = s, chunk = j, unit = sprintf("%s_c%d", s, j),
               fov_min = min(f[ch == j]), fov_max = max(f[ch == j]),
               n_fov = sum(ch == j), n_cells = sum(chunk_of == j))
  }))
  print(info)
  stopifnot(sum(info$n_cells) == n)
  write.csv(info, sprintf("chunks_%s.csv", s), row.names = FALSE)
  for (j in seq_len(k)) {
    i <- chunk_of == j
    saveRDS(list(counts = m[, i], meta = meta[i, ]), sprintf("cosmx_%s_c%d.rds", s, j))
  }
  writeLines(info$unit, sprintf("units_%s.txt", s))
  cat("saved", k, "chunks for", s, "\n")
}
