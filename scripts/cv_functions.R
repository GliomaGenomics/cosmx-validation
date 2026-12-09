run_cv <-
function(panel_df, cells, tag) {                                 # 一次完整的 CellVoteR 运行
  mk <- load_markers(markers = panel_df)                                   # 读入 panel
  mk$broad <- build_broad_marker_config(marker_list = mk$broad,
               priority_order = c("vasculature", "immune"),
               default_threshold = 0.25)                                   # 第一层粗分配置
  sce <- create_sce(counts = cnt_all[, cells],
                    cell_metadata = md[cells, c("orig.ident", "patient")]) # 建输入对象
  sce <- assess_cell_quality(sce, remove_failed_cells = FALSE)             # 算 QC 但不删细胞
  sce <- normalize_counts(sce)                                             # 归一化
  sce <- prepare_sce(sce, mk)                                              # HVG / PCA / 聚类
  res <- run_cellvoter(sce, return_full_output = TRUE)                     # 四个方法 + 两个 tie-breaker
  cons <- resolve_consensus_labels(label_list = res$labels,
            method_names = res$method_names,
            tie_breaker_names = res$tie_breaker_names,
            unassigned_label = "unknown",
            allow_even_split = FALSE, ordered_tiebreak = TRUE)             # 投票
  out <- data.frame(cell = colnames(sce), label = cons$label, method = cons$method,
                    as.data.frame(res$labels), check.names = FALSE)        # 每细胞：共识 label + 各方法 label
  saveRDS(res, paste0("cv_", tag, "_full.rds"))                            # 存完整输出
  write.csv(out, paste0("cv_", tag, ".csv"), row.names = FALSE)            # 存标签表
  out
}
summP <-
function(out, name) {                                             # 按病人汇总指标
  cells <- out$cell
  lab <- as.character(out$label)
  broad <- ifelse(lab == "unknown", "unknown", unname(catmap[lab]))        # 细 label → 大类
  malig <- md[cells, "cnv_malignancy_status"] == "malignant"               # CNV 真值
  do.call(rbind, lapply(unique(md[cells, "patient"]), function(p) {
    i <- md[cells, "patient"] == p
    tp <- sum(broad[i] == "cancer" & malig[i]); fp <- sum(broad[i] == "cancer" & !malig[i])
    fn <- sum(broad[i] != "cancer" & malig[i])
    data.frame(version = name, patient = p, n = sum(i),
               precision = round(tp/(tp+fp), 3), sensitivity = round(tp/(tp+fn), 3),
               mal_unknown = round(mean(broad[i & malig] == "unknown"), 3),   # 恶性 → unknown
               mal_normal  = round(mean(broad[i & malig] == "normal"), 3),    # 恶性 → normal
               n_AC = sum(lab[i] == "AC"), n_GPC = sum(lab[i] == "GPC"),
               n_OPC = sum(lab[i] == "OPC"), n_NPC = sum(lab[i] == "NPC"),
               n_Astro = sum(lab[i] == "Astrocyte"))
  }))
}
