# 用法: Rscript summarise_diag.R <seed>
# 方案第 12 节的汇总：把 naming_ / immune_ / pools_ / spill_ / unknown_（按单位）和 acgenes_（按样本）合成按样本的表，
# 并对照第 12 节写定的预测。输出 diag_summary_s<seed>.txt 和 diag_*_s<seed>.csv。
args <- commandArgs(trailingOnly = TRUE); seed <- as.integer(args[1])
setwd("/mnt/scratch/lblv543/cosmx_public")
sink(sprintf("diag_summary_s%d.txt", seed), split = TRUE)
cat("START", format(Sys.time()), "\n")
samples <- sprintf("um%02d", 8:15)
units_of <- function(s) { f <- sprintf("units_%s.txt", s); if (file.exists(f)) readLines(f) else s }
read_units <- function(prefix, s, suffix = sprintf("_s%d.csv", seed)) {
  fs <- sprintf("%s_%s%s", prefix, units_of(s), suffix); ok <- file.exists(fs)
  if (!all(ok)) cat(s, prefix, ": missing", sum(!ok), "of", length(fs), "\n")
  if (!any(ok)) return(NULL)
  do.call(rbind, lapply(fs[ok], read.csv, stringsAsFactors = FALSE))
}
out <- function(d, f, title) { if (is.null(d) || !nrow(d)) return(invisible(NULL)); rownames(d) <- NULL
  write.csv(d, f, row.names = FALSE); cat("\n=====", title, "\n"); print(d, row.names = FALSE); invisible(d) }

## 12.3 起名替代做法：恶性过半的簇里 cancer 赢的细胞比例，按样本 × 变体
NM <- list(); IM <- list(); PO <- list(); SP <- list(); UK <- list(); AC <- list()
for (s in samples) {
  d <- read_units("naming", s)
  if (!is.null(d)) {
    mm <- d[d$frac_ref_mal >= 0.5, ]
    a <- aggregate(cbind(fisher = n * (cat_fisher == "cancer"), hits = n * (cat_hits == "cancer"),
                         jacc = n * (cat_jacc == "cancer"), total = n) ~ markers + lists, mm, sum)
    a$sample <- s; NM[[s]] <- a
  }
  d <- read_units("immune", s)
  if (!is.null(d)) { tm <- d[d$frac_T >= 0.5, ]
    IM[[s]] <- data.frame(sample = s, T_major_clusters = nrow(tm), T_major_cells = sum(tm$n),
      package_winner = paste(names(sort(table(tm$package_winner), decreasing = TRUE)), collapse = "/"),
      cells_won_by_Tcell_fisher = sum(tm$n[tm$win_fisher == "T cell"]),
      cells_won_by_Tcell_hits = sum(tm$n[tm$win_hits == "T cell"]),
      example_hits = if (nrow(tm)) tm$hits[which.max(tm$n)] else "") }
  d <- read_units("pools", s)
  if (!is.null(d)) { w <- d$n_mal
    PO[[s]] <- cbind(sample = s, aggregate(cbind(mal_in_immune, mal_in_vasc, immune_in_other, vasc_in_other) ~ track, d,
      function(x) round(weighted.mean(x, w[seq_along(x)], na.rm = TRUE), 3))) }
  d <- read_units("spill", s)
  if (!is.null(d)) { a <- aggregate(cbind(detected = detected * n, n = n) ~ gene + group, d, sum)
    a$detected <- round(a$detected / a$n, 3); a$sample <- s; SP[[s]] <- a[, c("sample", "gene", "group", "n", "detected")] }
  d <- read_units("unknown", s)
  if (!is.null(d)) UK[[s]] <- data.frame(sample = s, n_mal = sum(d$n_mal), n_mal_unknown = sum(d$n_mal_unknown),
      one_category = sum(d$one_category), two_or_more = sum(d$two_or_more), with_unknown_vote = sum(d$with_unknown_vote))
  f <- sprintf("acgenes_%s.csv", s); if (file.exists(f)) AC[[s]] <- read.csv(f, stringsAsFactors = FALSE) else cat(s, ": acgenes missing\n")
}

nm <- do.call(rbind, NM)
if (!is.null(nm)) {
  nm$fisher <- round(nm$fisher / nm$total, 3); nm$hits <- round(nm$hits / nm$total, 3); nm$jacc <- round(nm$jacc / nm$total, 3)
  out(nm[, c("sample", "markers", "lists", "total", "fisher", "hits", "jacc")], sprintf("diag_naming_s%d.csv", seed),
      "12.3 share of malignant-majority cells (m1 + m3) won by a cancer label: markers x lists x score")
  cat("\n-- medians over samples\n")
  print(aggregate(cbind(fisher, hits, jacc) ~ markers + lists, nm, median), row.names = FALSE)
}
out(do.call(rbind, IM), sprintf("diag_immune_s%d.csv", seed), "12.5 T-cell-majority immune clusters: who wins")
out(do.call(rbind, PO), sprintf("diag_pools_s%d.csv", seed), "12.4 first-layer pool assignment (weighted by cells)")
sp <- do.call(rbind, SP)
if (!is.null(sp)) { w <- reshape(sp[, c("sample", "gene", "group", "detected")], idvar = c("sample", "gene"), timevar = "group", direction = "wide")
  out(w, sprintf("diag_spill_s%d.csv", seed), "12.4 gating genes: detection rate by reference group") }
out(do.call(rbind, UK), sprintf("diag_unknown_s%d.csv", seed), "12.4 reference-malignant cells still unknown after the tie step: categories among the four votes")

## 12.2 AC 基因检出率：跨样本按细胞数加权
ac <- do.call(rbind, AC)
if (!is.null(ac)) {
  wmean <- function(x, w) round(sum(x * w) / sum(w), 3)
  g <- split(ac, ac$gene)
  gt <- do.call(rbind, lapply(g, function(d) data.frame(gene = d$gene[1],
    in_AC_v1 = d$in_AC_v1[1], in_AC_neftel = d$in_AC_neftel[1], in_Astro_v1 = d$in_Astro_v1[1],
    det_malignant = wmean(d$det_malignant, d$n_cells_malignant),
    det_astrocytes = wmean(d$det_astrocytes, d$n_cells_astrocytes),
    det_immune = wmean(d$det_immune, d$n_cells_malignant),
    n_samples = nrow(d))))
  gt <- gt[order(-gt$det_malignant), ]
  out(gt, sprintf("diag_acgenes_s%d.csv", seed), "12.2 AC and Astrocyte list genes: detection rate (cell-weighted over samples)")
  cat("\n-- per list: median detection in malignant / astrocytes, genes with det_malignant >= 0.5\n")
  for (nm_ in c("in_AC_v1", "in_AC_neftel", "in_Astro_v1")) { i <- gt[[nm_]]
    cat(sprintf("%-14s n=%2d  malignant %.2f  astrocytes %.2f  det_mal>=0.5: %d\n", nm_, sum(i),
        median(gt$det_malignant[i]), median(gt$det_astrocytes[i]), sum(gt$det_malignant[i] >= 0.5))) }
  cat("shared AC_v1 & AC_neftel:", sum(gt$in_AC_v1 & gt$in_AC_neftel), "| AC_neftel & Astro_v1:", sum(gt$in_AC_neftel & gt$in_Astro_v1),
      "| AC_v1 & Astro_v1:", sum(gt$in_AC_v1 & gt$in_Astro_v1), "\n")
}
cat("END", format(Sys.time()), "\n"); sink()
