args <- commandArgs(trailingOnly = TRUE); s <- args[1]; v <- args[2]
uf <- sprintf("units_%s.txt", s); units <- if (file.exists(uf)) readLines(uf) else s
L <- lapply(units, function(u) as.matrix(read.csv(sprintf("xtab_type_cosmx_%s_%s_s1.csv", u, v), row.names = 1, check.names = FALSE)))
labs <- unique(unlist(lapply(L, colnames))); rows <- unique(unlist(lapply(L, rownames)))
M <- matrix(0, length(rows), length(labs), dimnames = list(rows, labs))
for (m in L) M[rownames(m), colnames(m)] <- M[rownames(m), colnames(m)] + m
cc <- intersect(c("AC","GPC","OPC","NPC","MES","Hypoxia","Cell cycle","Cilia","Stress","cancer_unresolved"), labs)
out <- data.frame(n = rowSums(M), to_cancer = rowSums(M[, cc, drop = FALSE]))
out$frac <- round(out$to_cancer / out$n, 3)
out$top_cancer <- apply(M[, cc, drop = FALSE], 1, function(x) { o <- order(-x)[1:2]; paste0(names(x)[o], " ", x[o], collapse = "; ") })
cat("\n==", s, v, "\n"); print(out[order(-out$to_cancer), ])
