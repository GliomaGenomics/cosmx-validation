# 用法: Rscript summarise_cosmx.R <seed> [版本,逗号分隔，默认 v1,base,nomura；可加 v1ac]
# 方案第 11 节：8 个 6K 样本全部跑完后，一次汇总。切块的样本先把各块的逐细胞结果合并回样本再算。
# 输出（都在 $SCRATCH/cosmx_public/，终端同步打印）：
#   all_layer1_s<seed>.csv     每样本 × 版本 × 规则：第一层
#   all_normal_s<seed>.csv     每样本 × 版本（带规则）：astrocytes / neurons / OPC / oligodendrocyte 去了哪里
#   all_layer2_v1_s<seed>.csv  v1 + 规则（= v2）：第 4 节第二层的对应表，每样本每参照类型落在对应 label 的比例
#   all_rescore_s<seed>.csv    每样本：恶性过半的簇里 A/B/C/D 下 cancer 赢的细胞数，Astrocyte 名单命中中位数
#   all_summary_s<seed>.txt    以上全部 + 第 5 节标准的判定
suppressMessages(library(CellVoteR))
args <- commandArgs(trailingOnly = TRUE); seed <- as.integer(args[1])
setwd("/mnt/scratch/lblv543/cosmx_public"); source("cosmx_common.R")
sink(sprintf("all_summary_s%d.txt", seed), split = TRUE)
cat("START", format(Sys.time()), "\n")

samples  <- sprintf("um%02d", 8:15)
versions <- if (length(args) >= 2) strsplit(args[2], ",")[[1]] else c("v1", "base", "nomura")
panels <- list(v1 = marker_panels$GBM$GBM_RNA_reference_panel_v1,
               base = marker_panels$GBM$gbmap_neftel_reduced,
               nomura = marker_panels$GBM$nomura,
               v1ac = make_v1ac(marker_panels$GBM$GBM_RNA_reference_panel_v1, marker_panels$GBM$gbmap_neftel_reduced))[versions]
catmaps <- lapply(panels, function(p) {
  p <- as.data.frame(p, stringsAsFactors = FALSE); p <- p[p$type == "fine", ]
  cm <- setNames(p$category, p$label); cm[!duplicated(names(cm))]
})
broad_of <- function(lab, cm) {
  lab <- as.character(lab)
  ifelse(lab == "unknown", "unknown",
    ifelse(grepl("_unresolved$", lab), sub("_unresolved$", "", lab), unname(cm[lab])))
}
units_of <- function(s) { f <- sprintf("units_%s.txt", s); if (file.exists(f)) readLines(f) else s }

## 读一个样本：参照标签 + 三个版本的逐细胞结果（缺的版本记 NULL）
load_sample <- function(s) {
  us <- units_of(s)
  md <- do.call(rbind, lapply(us, function(u) {
    x <- readRDS(sprintf("cosmx_%s.rds", u))$meta
    x <- as.data.frame(x, stringsAsFactors = FALSE)[, c("Cell_ID", "ref_malignant", "ref_type")]
    x$unit <- u; x
  }))
  rownames(md) <- md$Cell_ID
  res <- lapply(setNames(versions, versions), function(v) {
    fs <- sprintf("cv_cosmx_%s_%s_s%d.csv", us, v, seed)
    if (!all(file.exists(fs))) { cat(s, v, ": missing", sum(!file.exists(fs)), "of", length(fs), "unit outputs\n"); return(NULL) }
    o <- do.call(rbind, lapply(fs, function(f) read.csv(f, stringsAsFactors = FALSE)[, c("cell", "label", "label_tie")]))
    stopifnot(!anyDuplicated(o$cell), all(o$cell %in% md$Cell_ID))
    o
  })
  list(md = md, res = res, units = us)
}

L1 <- list(); NB <- list(); L2 <- list(); RS <- list(); COMP <- list()
map2 <- list(vasculature = c("Endothelial", "Mural cell"), Microglia = "Microglia", Macrophage = "Macrophage",
             Monocyte = "Monocyte", Tcells = "T cell", cDC = "DC", Neutrophil = character(0),
             oligodendrocyte = "Oligodendrocyte", astrocytes = "Astrocyte", neurons = "Neuron", OPC = "OPC normal")

for (s in samples) {
  x <- load_sample(s); md <- x$md
  mal <- md$ref_malignant == "malignant"
  st <- table(factor(md$ref_type[mal], levels = c("GPM", "PPR", "MTC", "NEU")))
  COMP[[s]] <- data.frame(sample = s, n = nrow(md), n_units = length(x$units), frac_mal = round(mean(mal), 3),
                          t(round(c(st / sum(st)), 2)),
                          astro = sum(md$ref_type == "astrocytes"), neurons = sum(md$ref_type == "neurons"),
                          OPC = sum(md$ref_type == "OPC"), oligo = sum(md$ref_type == "oligodendrocyte"))
  for (v in versions) {
    o <- x$res[[v]]; if (is.null(o)) next
    rm_ <- md[o$cell, "ref_malignant"] == "malignant"; rt <- md[o$cell, "ref_type"]
    for (rule in c("notie", "tie")) {
      lab <- if (rule == "tie") o$label_tie else o$label
      b <- broad_of(lab, catmaps[[v]])
      tp <- sum(b == "cancer" & rm_); fp <- sum(b == "cancer" & !rm_); fn <- sum(b != "cancer" & rm_)
      L1[[length(L1) + 1]] <- data.frame(sample = s, version = v, rule = rule, n = length(b),
        ref_mal_called_cancer = round(tp / (tp + fn), 3), cancer_calls_ref_mal = round(tp / (tp + fp), 3),
        base_rate = round(mean(rm_), 3), ref_nonmal_called_cancer = round(fp / sum(!rm_), 3),
        ref_mal_unknown = round(mean(b[rm_] == "unknown"), 3), ref_mal_normal = round(mean(b[rm_] == "normal"), 3),
        ref_mal_to_Astrocyte = round(mean(lab[rm_] == "Astrocyte"), 3))
    }
    lab <- o$label_tie; b <- broad_of(lab, catmaps[[v]])
    for (t in c("astrocytes", "neurons", "OPC", "oligodendrocyte")) {
      i <- rt == t; if (sum(i) == 0) next
      tl <- sort(table(lab[i]), decreasing = TRUE)
      NB[[length(NB) + 1]] <- data.frame(sample = s, version = v, ref_type = t, n = sum(i),
        to_cancer = round(mean(b[i] == "cancer"), 3), to_unknown = round(mean(b[i] == "unknown"), 3),
        top_labels = paste0(names(tl)[1:min(3, length(tl))], " ", round(tl[1:min(3, length(tl))] / sum(i), 2), collapse = "; "))
    }
    if (v == "v1") for (t in names(map2)) {
      i <- rt == t; if (sum(i) == 0) next
      L2[[length(L2) + 1]] <- data.frame(sample = s, ref_type = t, n = sum(i),
        to_matching_label = round(mean(lab[i] %in% map2[[t]]), 3))
    }
  }
  ## 重新打分：各单位的 csv 合起来
  rf <- sprintf("rescore_cosmx_%s_s%d.csv", x$units, seed)
  if (all(file.exists(rf))) {
    r <- do.call(rbind, lapply(rf, read.csv, stringsAsFactors = FALSE)); mm <- r[r$frac_ref_mal >= 0.5, ]
    hits <- as.numeric(sub("/.*", "", mm$A_Astro))
    RS[[s]] <- data.frame(sample = s, mal_major_cells = sum(mm$n),
      A_cancer = sum(mm$n[mm$A_cat == "cancer"]), B_cancer = sum(mm$n[mm$B_cat == "cancer"]),
      C_cancer = sum(mm$n[mm$C_cat == "cancer"]), D_cancer = sum(mm$n[mm$D_cat == "cancer"]),
      astro_hits_median = median(hits), astro_hits_range = paste(range(hits), collapse = "-"))
  } else cat(s, ": rescore outputs missing for", sum(!file.exists(rf)), "of", length(rf), "units\n")
}

out <- function(lst, f, title) {
  if (!length(lst)) return(invisible(NULL)); d <- do.call(rbind, lst); rownames(d) <- NULL
  write.csv(d, f, row.names = FALSE); cat("\n=====", title, "\n"); print(d, row.names = FALSE); invisible(d)
}
out(COMP, sprintf("all_composition_s%d.csv", seed), "composition (state shares among malignant cells)")
l1 <- out(L1, sprintf("all_layer1_s%d.csv", seed), "layer 1")
out(NB, sprintf("all_normal_s%d.csv", seed), "normal brain cells, with tie step")
l2 <- out(L2, sprintf("all_layer2_v1_s%d.csv", seed), "layer 2, v1 + tie step (= v2), share landing on the matching label")
out(RS, sprintf("all_rescore_s%d.csv", seed), "rescore, malignant-majority clusters (m1 + m3)")

## 第 5 节：只在 8 个样本都有 v1 和 base 结果时判
v2 <- l1[l1$version == "v1" & l1$rule == "tie", ]; bs <- l1[l1$version == "base" & l1$rule == "notie", ]
if (nrow(v2) == 8 && nrow(bs) == 8) {
  cat("\n===== Section 5 criteria (v2 = v1 + tie step), medians over 8 samples\n")
  m1 <- median(v2$ref_mal_called_cancer); m2 <- median(v2$ref_nonmal_called_cancer); m3 <- median(v2$cancer_calls_ref_mal, na.rm = TRUE)  # um14 无 cancer 判定时为 NaN，去掉
  cat(sprintf("ref malignant called cancer   %.3f  (>= 0.90)  %s\n", m1, ifelse(m1 >= 0.90, "PASS", "FAIL")))
  cat(sprintf("ref non-malignant called cancer %.3f (<= 0.10)  %s\n", m2, ifelse(m2 <= 0.10, "PASS", "FAIL")))
  cat(sprintf("cancer calls that are ref malignant %.3f (>= 0.90)  %s  [NaN samples dropped: %d]\n", m3, ifelse(m3 >= 0.90, "PASS", "FAIL"), sum(is.na(v2$cancer_calls_ref_mal))))
  five <- l2[l2$ref_type %in% c("Microglia", "Macrophage", "Tcells", "oligodendrocyte", "vasculature"), ]
  for (t in unique(five$ref_type)) { mt <- median(five$to_matching_label[five$ref_type == t])
    cat(sprintf("layer 2 %-16s %.3f (>= 0.70)  %s\n", t, mt, ifelse(mt >= 0.70, "PASS", "FAIL"))) }
  mg <- merge(v2, bs, by = "sample", suffixes = c("_v2", "_base"))
  ok <- with(mg, ref_mal_called_cancer_v2 >= ref_mal_called_cancer_base - 0.02 &
                 ref_nonmal_called_cancer_v2 <= ref_nonmal_called_cancer_base + 0.02 &
                 cancer_calls_ref_mal_v2 >= cancer_calls_ref_mal_base - 0.02)
  cat("v2 not worse than base on all three layer-1 numbers:", sum(ok), "of 8 samples;",
      "worse in:", paste(mg$sample[!ok], collapse = " "), "\n")
} else cat("\nSection 5 not evaluated: v1 tie rows", nrow(v2), "/ 8, base rows", nrow(bs), "/ 8\n")
if ("v1ac" %in% versions) {
  va <- l1[l1$version == "v1ac" & l1$rule == "tie", ]
  if (nrow(va) == 8) {
    cat("\n===== Section 12.1: v1ac (v1 with Neftel AC) + tie step, medians over 8 samples (same thresholds as Section 5, for reference only)\n")
    cat(sprintf("ref malignant called cancer   %.3f\n", median(va$ref_mal_called_cancer)))
    cat(sprintf("ref non-malignant called cancer %.3f\n", median(va$ref_nonmal_called_cancer)))
    cat(sprintf("cancer calls that are ref malignant %.3f\n", median(va$cancer_calls_ref_mal, na.rm = TRUE)))
    cat(sprintf("ref malignant called Astrocyte %.3f\n", median(va$ref_mal_to_Astrocyte)))
  } else cat("\nv1ac rows", nrow(va), "/ 8\n")
}
cat("END", format(Sys.time()), "\n")
sink()
