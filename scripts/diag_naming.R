# 用法: Rscript diag_naming.R <unit> <seed>
# 方案第 12 节 12.3（起名一步的替代做法）和 12.5（免疫池）。只重新打分，不重新聚类，用 v1 那次运行的 m1、m3 簇。
# 对每条轨道：三套 marker（any = 包的做法；some = pval.type "some"；filt = any 去掉"普遍 marker"）
#            × 两套名单（v1、base）× 三种打分（fisher = 包的做法；hits = 命中数；jacc = Jaccard）。
# 输出 naming_<unit>_s<seed>.csv（other 池每簇一行 × 组合）、immune_<unit>_s<seed>.csv（免疫池每簇一行）、
#      ubiq_<unit>_s<seed>.txt（被过滤的普遍 marker）、naming_<unit>_s<seed>.log
suppressMessages({library(SingleCellExperiment); library(scran); library(CellVoteR)})
args <- commandArgs(trailingOnly = TRUE); u <- args[1]; seed <- as.integer(args[2])
setwd("/mnt/scratch/lblv543/cosmx_public"); source("cosmx_common.R")
stem <- sprintf("naming_%s_s%d", u, seed); sink(paste0(stem, ".log"), split = TRUE)
cat("START", format(Sys.time()), u, seed, "\n")

r <- readRDS(sprintf("cv_cosmx_%s_v1_s%d_full.rds", u, seed)); sce <- r$sce
md <- as.data.frame(readRDS(sprintf("cosmx_%s.rds", u))$meta, stringsAsFactors = FALSE)
stopifnot(nrow(md) == ncol(sce), all(md$Cell_ID == colnames(sce)))
genes <- rownames(sce); univ <- genes[Matrix::rowSums(counts(sce)) > 0]
V1 <- panel_lists(marker_panels$GBM$GBM_RNA_reference_panel_v1, univ)
BA <- panel_lists(marker_panels$GBM$gbmap_neftel_reduced, univ)
LISTS <- list(v1 = V1, base = BA)
other_v1 <- V1$lists[V1$cat[names(V1$lists)] %in% c("cancer", "normal")]
other_ba <- BA$lists[BA$cat[names(BA$lists)] %in% c("cancer", "normal")]
imm_v1   <- V1$lists[V1$cat[names(V1$lists)] == "immune"]

rows <- list(); irows <- list(); ub_all <- list()
for (t in c("m1", "m3")) {
  cl <- as.character(colData(sce)[[TRACK_COL[[t]]]])
  pool <- cluster_pool(r$full_output[[TRACK_METHOD[[t]]]]$scores, V1$cat)
  cat("\n=====", t, "| clusters", length(unique(cl)), "| pools:", paste(names(table(pool)), table(pool), collapse = " "), "\n")

  mk_any  <- findMarkers(sce, groups = cl, assay.type = "logcounts", test.type = "wilcox",
                         direction = "up", pval.type = "any", min.prop = 0.25)
  mk_some <- findMarkers(sce, groups = cl, assay.type = "logcounts", test.type = "wilcox",
                         direction = "up", pval.type = "some")
  ranked_any  <- lapply(mk_any, rank_markers)
  ranked_some <- lapply(mk_some, rank_markers)
  top <- list(any = lapply(ranked_any, head, 100), some = lapply(ranked_some, head, 100))
  # 普遍 marker：在至少一半的簇（全部池子）的前 100 里都出现的基因
  freq <- table(unlist(top$any)); ubiq <- names(freq)[freq >= 0.5 * length(top$any)]
  ub_all[[t]] <- ubiq
  cat("ubiquitous markers (", length(ubiq), "): ", paste(ubiq, collapse = " "), "\n", sep = "")
  top$filt <- lapply(ranked_any, function(x) head(setdiff(x, ubiq), 100))

  # 复现检查：any + v1 + fisher 应与包的赢家一致
  sc <- as.data.frame(r$full_output[[TRACK_METHOD[[t]]]]$scores, stringsAsFactors = FALSE)
  oth <- names(pool)[pool == "other"]; oth <- intersect(oth, unique(cl))
  rep <- sum(sapply(oth, function(k) winners(score_lists(top$any[[k]], other_v1, univ))[["fisher"]] ==
                                     as.character(sc$marker_set_name[sc$cluster_name == k])))
  cat("reproduce package winners (any, v1, fisher):", rep, "/", length(oth), "\n")

  for (k in oth) {
    i <- cl == k; st <- sort(table(md$ref_type[i]), decreasing = TRUE)
    base_row <- data.frame(unit = u, track = t, cluster = k, n = sum(i),
      frac_ref_mal = round(mean(md$ref_malignant[i] == "malignant"), 3),
      top_ref = paste0(names(st)[1:min(3, length(st))], " ", st[1:min(3, length(st))], collapse = "; "))
    for (m in names(top)) for (ln in names(LISTS)) {
      L <- if (ln == "v1") other_v1 else other_ba; ct <- LISTS[[ln]]$cat
      s <- score_lists(top[[m]][[k]], L, univ); w <- winners(s)
      rows[[length(rows) + 1]] <- cbind(base_row, data.frame(markers = m, lists = ln,
        win_fisher = w[["fisher"]], cat_fisher = unname(ct[w[["fisher"]]]),
        win_hits = w[["hits"]], cat_hits = unname(ct[w[["hits"]]]),
        win_jacc = w[["jacc"]], cat_jacc = unname(ct[w[["jacc"]]]),
        hits_AC = sprintf("%d/%d", s["AC", "hits"], s["AC", "n"]),
        hits_Astro = sprintf("%d/%d", s["Astrocyte", "hits"], s["Astrocyte", "n"])))
    }
  }

  # 免疫池：v1 的免疫名单，any marker
  imm <- names(pool)[pool == "immune"]; imm <- intersect(imm, unique(cl))
  for (k in imm) {
    i <- cl == k; st <- sort(table(md$ref_type[i]), decreasing = TRUE)
    s <- score_lists(top$any[[k]], imm_v1, univ); w <- winners(s)
    irows[[length(irows) + 1]] <- data.frame(unit = u, track = t, cluster = k, n = sum(i),
      frac_T = round(mean(md$ref_type[i] == "Tcells"), 3),
      frac_ref_mal = round(mean(md$ref_malignant[i] == "malignant"), 3),
      top_ref = paste0(names(st)[1:min(3, length(st))], " ", st[1:min(3, length(st))], collapse = "; "),
      package_winner = as.character(sc$marker_set_name[sc$cluster_name == k])[1],
      win_fisher = w[["fisher"]], win_hits = w[["hits"]],
      hits = paste(sprintf("%s %d/%d", rownames(s), s[, "hits"], s[, "n"]), collapse = "; "),
      top20 = paste(head(top$any[[k]], 20), collapse = " "))
  }
}
res <- do.call(rbind, rows); write.csv(res, paste0(stem, ".csv"), row.names = FALSE)
if (length(irows)) write.csv(do.call(rbind, irows), sprintf("immune_%s_s%d.csv", u, seed), row.names = FALSE)
writeLines(c(paste("m1:", paste(ub_all$m1, collapse = " ")), paste("m3:", paste(ub_all$m3, collapse = " "))),
           sprintf("ubiq_%s_s%d.txt", u, seed))

cat("\n===== malignant-majority clusters: cells won by a cancer label, by variant (m1 + m3)\n")
mm <- res[res$frac_ref_mal >= 0.5, ]
agg <- aggregate(cbind(fisher = n * (cat_fisher == "cancer"), hits = n * (cat_hits == "cancer"),
                       jacc = n * (cat_jacc == "cancer"), total = n) ~ markers + lists, mm, sum)
print(agg, row.names = FALSE)
cat("END", format(Sys.time()), "\n"); sink()
