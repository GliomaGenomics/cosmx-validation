suppressPackageStartupMessages(library(Matrix))
args <- commandArgs(trailingOnly = TRUE); S <- args[1]; s <- tolower(S)
d <- file.path(S, s)
genes <- readLines(file.path(d, "genes.tsv"))
cells <- readLines(file.path(d, "cells.tsv"))
m <- readMM(file.path(d, "matrix.mtx")) 
stopifnot(nrow(m) == length(cells), ncol(m) == length(genes))
m <- t(m); m <- as(m, "CsparseMatrix")
dimnames(m) <- list(genes, cells)
cat(S, ": ", nrow(m), "genes x", ncol(m), "cells, nnz", length(m@x), "\n")
e <- new.env(); load("mData_CosMx1k_CosMx6k.RData", envir = e)
meta <- e$mData_CosMx1k_CosMx6k
meta <- as.data.frame(meta, stringsAsFactors = FALSE)
meta <- meta[meta$Sample_ID == s, ]
cat("metadata rows for", s, ":", nrow(meta), "\n")
key <- as.character(meta$Cell_ID)
hit <- match(cells, key)
if (mean(!is.na(hit)) < 0.99) hit <- match(sub(paste0("^", s, "_"), "", cells), key)
cat("cells matched:", sum(!is.na(hit)), "/", length(cells), "\n")
stopifnot(mean(!is.na(hit)) > 0.99)
meta <- meta[hit, ]; rownames(meta) <- cells
keep <- !is.na(hit); m <- m[, keep]; meta <- meta[keep, ]
mal <- c("GPM", "PPR", "MTC", "NEU", "tumor_unclassified")
meta$ref_malignant <- ifelse(meta$cellType %in% mal, "malignant", "non_malignant")
meta$ref_type <- as.character(meta$cellType)
meta$ref_type[meta$ref_type == "neuron"] <- "neurons"
print(table(meta$ref_malignant)); print(sort(table(meta$ref_type), decreasing = TRUE))
saveRDS(list(counts = m, meta = meta), file.path(sprintf("cosmx_%s.rds", s)))
cat("saved cosmx_", s, ".rds\n", sep = "")
