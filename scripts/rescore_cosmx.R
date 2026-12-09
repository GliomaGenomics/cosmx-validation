# 用法: Rscript rescore_cosmx.R <sample> <seed>
# 验证方案第 10.2 节：只重新打分，不重新聚类。
# 取 v1 那次运行的 m1、m3 两条轨道（全基因聚类）的 other 池子簇，用与包相同的参数重算每簇前 100 个 marker，
# 再对四组名单做 Fisher 检验，看每簇谁赢：
#   A = v1 原样（必须复现包的赢家，否则结果不用）
#   B = v1，AC 加回 11-12 删掉的 11 个基因
#   C = v1，AC 换成 base 的 AC
#   D = base 原样（对照 base 那次运行，复现检查）
# 输出: rescore_cosmx_<sample>_s<seed>.txt（终端同步打印）、rescore_cosmx_<sample>_s<seed>.csv（每簇一行）
suppressMessages({library(SingleCellExperiment); library(scran); library(CellVoteR)})
args <- commandArgs(trailingOnly = TRUE); smp <- args[1]; seed <- as.integer(args[2])
setwd("/mnt/scratch/lblv543/cosmx_public")
stem <- sprintf("rescore_cosmx_%s_s%d", smp, seed)
sink(paste0(stem, ".txt"), split = TRUE)
cat("START", format(Sys.time()), smp, seed, "\n")

## 两次运行的完整输出 + 参照标签
rv1 <- readRDS(sprintf("cv_cosmx_%s_v1_s%d_full.rds", smp, seed))
rb  <- readRDS(sprintf("cv_cosmx_%s_base_s%d_full.rds", smp, seed))
sce <- rv1$sce
md <- as.data.frame(readRDS(sprintf("cosmx_%s.rds", smp))$meta, stringsAsFactors = FALSE)
stopifnot(nrow(md) == ncol(sce), all(md$Cell_ID == colnames(sce)))   # 细胞顺序一致才往下走
rownames(md) <- colnames(sce)

## m1、m3 的簇是否与名单无关：v1 和 base 两次运行的簇归属逐细胞比
tracks <- c(m1 = "broad_cluster_sub_m1", m3 = "broad_enrichment_sub_m3")
meth   <- c(m1 = "method_1", m3 = "method_3")
for (t in names(tracks)) {
  a <- as.character(colData(rv1$sce)[[tracks[t]]]); b <- as.character(colData(rb$sce)[[tracks[t]]])
  cat(t, ": clusters identical between v1 and base runs:", identical(a, b),
      "| cells with same cluster:", sum(a == b), "/", length(a), "\n")
}

## 基因名修正：与 run_cosmx.R 同一套
alias <- c(CYR61 = "CCN1", GPR56 = "ADGRG1", HN1 = "JPT1", PPAP2B = "PLPP3", ERO1L = "ERO1A",
           HMP19 = "NSG2", TMEM206 = "PACC1", HRASLS = "PLAAT1", C8orf4 = "TCIM", LPPR1 = "PLPPR1",
           "Sep-03" = "SEPTIN3", METL7B = "METTL7B",
           FAM129A = "NIBAN1", FAM129C = "NIBAN3", DOPEY2 = "DOP1B", KIAA1551 = "RESF1",
           PALM2 = "PALM2AKAP2", FAM196A = "INSYN2A", FAM19A1 = "TAFA1", FAM19A2 = "TAFA2",
           "KLRC4-KLRK1" = "KLRK1", IARS = "IARS1", GARS = "GARS1", MARS = "MARS1", WARS = "WARS1",
           YARS = "YARS1", KIAA1211 = "CRACD", MARCH1 = "MARCHF1", FAM189A2 = "ENTREP1", CASC1 = "DNAI7",
           TCTEX1D1 = "DYNLT5", WDR78 = "DNAI4", CCDC173 = "CFAP210", SDPR = "CAVIN2", C1orf186 = "RHEX",
           SLC9A3R2 = "NHERF2")
genes <- rownames(sce); lg <- tolower(genes)
fix_one <- function(g) {
  if (g %in% genes) return(g)
  j <- match(tolower(g), lg); if (!is.na(j)) return(genes[j])
  if (g %in% names(alias) && alias[[g]] %in% genes) return(alias[[g]])
  NA_character_
}
fix <- function(v) { v <- vapply(v, fix_one, character(1), USE.NAMES = FALSE); unique(v[!is.na(v)]) }

## Fisher 的背景：数据里检测到的基因
univ <- genes[Matrix::rowSums(counts(sce)) > 0]
cat("genes in data:", length(genes), "| detected (Fisher universe):", length(univ), "\n")

## other 池名单（cancer + normal），按 label 分组
other_lists <- function(p) {
  p <- as.data.frame(p, stringsAsFactors = FALSE)
  p <- p[p$type == "fine" & p$category %in% c("cancer", "normal"), ]
  L <- lapply(split(p$marker, p$label), function(v) intersect(fix(v), univ))
  list(lists = L, cat = setNames(p$category, p$label)[!duplicated(p$label)])
}
v1   <- other_lists(marker_panels$GBM$GBM_RNA_reference_panel_v1)
base <- other_lists(marker_panels$GBM$gbmap_neftel_reduced)

removed11 <- c("GPC5", "NRG3", "NEBL", "NTRK2", "ITPKB", "RYR3", "DPP10", "ADCY2", "AQP4", "F3", "ARHGEF4")
back <- intersect(fix(removed11), univ)
cat("11 removed AC genes present in data:", length(back), ":", paste(back, collapse = " "), "\n")

VAR <- list(A = v1$lists, B = v1$lists, C = v1$lists, D = base$lists)
VAR$B$AC <- union(v1$lists$AC, back)
VAR$C$AC <- base$lists$AC
CAT <- list(A = v1$cat, B = v1$cat, C = v1$cat, D = base$cat)
cat("AC list length (genes in data): A", length(VAR$A$AC), "| B", length(VAR$B$AC),
    "| C", length(VAR$C$AC), "| D", length(VAR$D$AC), "| Astrocyte:", length(VAR$A$Astrocyte), "\n")

## 一簇对一组名单：Fisher（单侧，富集）和 similarity = 重合数 / 名单在数据里的基因数
score <- function(top, L) {
  t(sapply(L, function(g) {
    a <- sum(top %in% g); b <- length(g) - a; c <- length(top) - a; d <- length(univ) - a - b - c
    c(hits = a, n = length(g), p = fisher.test(matrix(c(a, b, c, d), 2), alternative = "greater")$p.value,
      sim = a / length(g))
  }))
}

## 每簇前 100 个 marker（与包同参数）；比较对象分两种，哪种复现包的打分就用哪种
top100 <- function(sce_sub, groups) {
  mk <- findMarkers(sce_sub, groups = groups, assay.type = "logcounts", test.type = "wilcox",
                    direction = "up", pval.type = "any", min.prop = 0.25)
  lapply(mk, function(tab) {
    tab <- tab[order(tab$FDR, -tab$summary.AUC), ]
    ok <- rownames(tab)[tab$FDR <= 0.05 & tab$summary.AUC >= 0.6]
    head(c(ok, setdiff(rownames(tab), ok)), 100)
  })
}

rows <- list()
for (t in names(tracks)) {
  cl <- as.character(colData(sce)[[tracks[t]]])
  sc_v1 <- as.data.frame(rv1$full_output[[meth[t]]]$scores)
  sc_b  <- as.data.frame(rb$full_output[[meth[t]]]$scores)
  pool <- sc_v1$cluster_name[v1$cat[as.character(sc_v1$marker_set_name)] %in% c("cancer", "normal")]
  pool <- intersect(pool, unique(cl))
  cat("\n=====", t, "| other-pool clusters:", length(pool), ":", paste(pool, collapse = " "), "\n")

  # 两种做法：pool = 只在 other 池子簇之间比；all = 和全部子簇比
  in_pool <- cl %in% pool
  T_pool <- top100(sce[, in_pool], cl[in_pool])
  T_all  <- top100(sce, cl)[pool]
  agree <- function(TT, sc, L) {
    sum(sapply(pool, function(k) {
      s <- score(TT[[k]], L); w <- rownames(s)[which.min(s[, "p"])]
      pk <- sc[sc$cluster_name == k, ]
      if (nrow(pk) != 1) return(FALSE)                 # 该次运行里没有这个簇名
      w ==as.character(pk$marker_set_name) && abs(s[w, "sim"] - pk$similarity) < 0.005
    }))
  }
  a_pool <- agree(T_pool, sc_v1, VAR$A); a_all <- agree(T_all, sc_v1, VAR$A)
  cat("reproduce v1 winners + similarity:  pool-only", a_pool, "/", length(pool),
      "| all clusters", a_all, "/", length(pool), "\n")
  TT <- if (a_pool >= a_all) T_pool else T_all
  cat("using:", if (a_pool >= a_all) "pool-only" else "all clusters", "\n")
  cat("reproduce base winners + similarity:", agree(TT, sc_b, VAR$D), "/", length(pool),
      "(base run clusters identical to v1 run above? if not, D is only approximate)\n")
  if (max(a_pool, a_all) < length(pool)) cat("WARNING: variant A does not fully reproduce the package; read B and C with caution\n")

  for (k in pool) {
    i <- cl == k; st <- sort(table(md$ref_type[i]), decreasing = TRUE)
    r <- data.frame(track = t, cluster = k, n = sum(i),
                    frac_ref_mal = round(mean(md$ref_malignant[i] == "malignant"), 3),
                    top_ref = paste0(names(st)[1:min(3, length(st))], " ", st[1:min(3, length(st))], collapse = "; "))
    for (v in names(VAR)) {
      s <- score(TT[[k]], VAR[[v]]); w <- rownames(s)[which.min(s[, "p"])]
      r[[paste0(v, "_win")]]  <- w
      r[[paste0(v, "_cat")]]  <- unname(CAT[[v]][w])
      r[[paste0(v, "_sim")]]  <- round(s[w, "sim"], 2)
      r[[paste0(v, "_AC")]]   <- sprintf("%d/%d", s["AC", "hits"], s["AC", "n"])
      r[[paste0(v, "_Astro")]] <- sprintf("%d/%d", s["Astrocyte", "hits"], s["Astrocyte", "n"])
    }
    rows[[length(rows) + 1]] <- r
  }
}
res <- do.call(rbind, rows)
write.csv(res, paste0(stem, ".csv"), row.names = FALSE)

cat("\n===== per cluster (A = v1, B = v1 + 11 AC genes back, C = v1 with base AC, D = base)\n")
print(res[, c("track", "cluster", "n", "frac_ref_mal", "A_win", "A_AC", "A_Astro", "B_win", "B_AC",
              "C_win", "C_AC", "D_win", "D_AC", "D_Astro")], row.names = FALSE)

cat("\n===== malignant-majority clusters (frac_ref_mal >= 0.5): cells in clusters won by a cancer label\n")
mm <- res[res$frac_ref_mal >= 0.5, ]
for (t in unique(mm$track)) {
  x <- mm[mm$track == t, ]
  cat(t, "| clusters", nrow(x), "| cells", sum(x$n), "|",
      paste(sapply(names(VAR), function(v) sprintf("%s %d", v, sum(x$n[x[[paste0(v, "_cat")]] == "cancer"]))), collapse = "  "), "\n")
}
cat("END", format(Sys.time()), "\n")
sink()
