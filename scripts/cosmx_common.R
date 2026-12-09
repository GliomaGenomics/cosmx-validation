# 公用函数：基因名别名表与修正、名单读取、簇对名单的打分、簇归属读取。被 diag_*.R 和 run_cosmx.R 的 v1ac 分支 source。
ALIAS <- c(CYR61 = "CCN1", GPR56 = "ADGRG1", HN1 = "JPT1", PPAP2B = "PLPP3", ERO1L = "ERO1A",
           HMP19 = "NSG2", TMEM206 = "PACC1", HRASLS = "PLAAT1", C8orf4 = "TCIM", LPPR1 = "PLPPR1",
           "Sep-03" = "SEPTIN3", METL7B = "METTL7B",
           FAM129A = "NIBAN1", FAM129C = "NIBAN3", DOPEY2 = "DOP1B", KIAA1551 = "RESF1",
           PALM2 = "PALM2AKAP2", FAM196A = "INSYN2A", FAM19A1 = "TAFA1", FAM19A2 = "TAFA2",
           "KLRC4-KLRK1" = "KLRK1", IARS = "IARS1", GARS = "GARS1", MARS = "MARS1", WARS = "WARS1",
           YARS = "YARS1", KIAA1211 = "CRACD", MARCH1 = "MARCHF1", FAM189A2 = "ENTREP1", CASC1 = "DNAI7",
           TCTEX1D1 = "DYNLT5", WDR78 = "DNAI4", CCDC173 = "CFAP210", SDPR = "CAVIN2", C1orf186 = "RHEX",
           SLC9A3R2 = "NHERF2")

# 精确 -> 忽略大小写 -> 别名表；修不回的为 NA
fix_genes <- function(v, genes) {
  lg <- tolower(genes)
  vapply(v, function(g) {
    if (g %in% genes) return(g)
    j <- match(tolower(g), lg); if (!is.na(j)) return(genes[j])
    if (g %in% names(ALIAS) && ALIAS[[g]] %in% genes) return(ALIAS[[g]])
    NA_character_
  }, character(1), USE.NAMES = FALSE)
}

# 一张 panel 的 fine 名单，按 label 分组，只留数据里有的基因；可按 category 过滤
panel_lists <- function(panel_df, genes, categories = NULL) {
  p <- as.data.frame(panel_df, stringsAsFactors = FALSE)
  p <- p[p$type == "fine", ]
  if (!is.null(categories)) p <- p[p$category %in% categories, ]
  p$marker <- fix_genes(p$marker, genes)
  p <- p[!is.na(p$marker), ]
  L <- lapply(split(p$marker, p$label), unique)
  list(lists = L, cat = setNames(p$category, p$label)[!duplicated(p$label)])
}

# v1 的 AC 换成 Neftel（gbmap_neftel_reduced）的 AC，其余不动（方案第 12 节 12.1）
make_v1ac <- function(v1_panel, base_panel) {
  p <- as.data.frame(v1_panel, stringsAsFactors = FALSE)
  b <- as.data.frame(base_panel, stringsAsFactors = FALSE)
  stopifnot(identical(colnames(p), colnames(b)))
  rbind(p[!(p$type == "fine" & p$label == "AC"), ], b[b$type == "fine" & b$label == "AC", ])
}

# 一簇的前 100 个 marker 对一组名单：Fisher（单侧）、命中数、Jaccard、similarity = 命中 / 名单长度
score_lists <- function(top, L, univ) {
  t(sapply(L, function(g) {
    a <- sum(top %in% g); b <- length(g) - a; c <- length(top) - a; d <- length(univ) - a - b - c
    c(hits = a, n = length(g),
      p = fisher.test(matrix(c(a, b, c, d), 2), alternative = "greater")$p.value,
      sim = a / length(g), jacc = a / (length(g) + length(top) - a))
  }))
}

# 三种打分各自的赢家（Fisher p 最小；命中最多；Jaccard 最大），平手取先出现的
winners <- function(s) {
  c(fisher = rownames(s)[which.min(s[, "p"])],
    hits   = rownames(s)[which.max(s[, "hits"])],
    jacc   = rownames(s)[which.max(s[, "jacc"])])
}

# 与包相同的排序：FDR <= 0.05 且 AUC >= 0.6 的在前，其余按原序补；返回整条排好的基因向量
rank_markers <- function(tab) {
  tab <- tab[order(tab$FDR, -tab$summary.AUC), ]
  ok <- rownames(tab)[tab$FDR <= 0.05 & tab$summary.AUC >= 0.6]
  c(ok, setdiff(rownames(tab), ok))
}

# 四条轨道的子簇列名
TRACK_COL <- c(m1 = "broad_cluster_sub_m1", m2 = "broad_cluster_sub_m2",
               m3 = "broad_enrichment_sub_m3", m4 = "broad_enrichment_sub_m4")
TRACK_METHOD <- c(m1 = "method_1", m2 = "method_2", m3 = "method_3", m4 = "method_4")

# 每个子簇所在的池子：由该次运行里赢家 label 的大类决定（cancer / normal -> other）
cluster_pool <- function(scores, cat) {
  sc <- as.data.frame(scores, stringsAsFactors = FALSE)
  w <- unname(cat[as.character(sc$marker_set_name)])
  w[w %in% c("cancer", "normal")] <- "other"
  setNames(w, as.character(sc$cluster_name))
}
