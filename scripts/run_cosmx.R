# 用法: Rscript run_cosmx.R <sample> <version> <seed>
#   sample  : um08 ... um15（小写，与 cosmx_<sample>.rds 对应）
#   version : v1   = 包内 GBM_RNA_reference_panel_v1
#             base = 包内 gbmap_neftel_reduced
#   seed    : 整数
# 一次运行 CellVoteR，然后在输出上加同大类平票规则，两种结果都报（方案第 3 节的三个版本
# 由此得到：v2 = v1 + 规则，v2 不带规则 = v1 不带规则，base = base 不带规则；base + 规则作附加列）。
# 输出（前缀 cosmx_<sample>_<version>_s<seed>）：
#   cv_*.csv        逐细胞：共识 label / method、四个方法的票、规则后的 label_tie / method_tie
#   cv_*_full.rds   run_cv 的完整输出
#   summ_*.csv      第一层指标，两行（notie / tie）
#   xtab_type_*.csv 第二层：参照类型 x label_tie（全部细胞）
#   xtab_state_*.csv 第三层：参照恶性状态 x label_tie（参照恶性细胞）
#   cov_*.csv       名单在该样本基因上的覆盖，按 label
#   log_*.txt

args <- commandArgs(trailingOnly = TRUE)
smp <- args[1]; ver <- args[2]; seed <- as.integer(args[3])
tag <- paste0("cosmx_", smp, "_", ver, "_s", seed)
setwd("/mnt/scratch/lblv543/cosmx_public")
sink(paste0("log_", tag, ".txt"), split = TRUE)
cat("START", format(Sys.time()), smp, ver, seed, "\n")

suppressMessages({library(CellVoteR); library(Matrix)})
source("../cellvoter/cv_functions.R")
stopifnot(exists("resolve_category_ties"))   # 需要 11-30 合并后的 CellVoteR

## 数据：prep_cosmx.R 的输出
obj <- readRDS(sprintf("cosmx_%s.rds", smp))
cnt_all <- obj$counts
md <- obj$meta
md <- as.data.frame(md, stringsAsFactors = FALSE)
rownames(md) <- colnames(cnt_all)
md$orig.ident <- smp; md$patient <- smp          # run_cv 建 sce 时要这两列
cat("cells:", ncol(cnt_all), " genes:", nrow(cnt_all), "\n")

## panel：两个固定版本，都取自包内
panel_df <- switch(ver,
  v1   = marker_panels$GBM$GBM_RNA_reference_panel_v1,
  base = marker_panels$GBM$gbmap_neftel_reduced,
  nomura = marker_panels$GBM$nomura,
  v1ac = { source("cosmx_common.R"); make_v1ac(marker_panels$GBM$GBM_RNA_reference_panel_v1, marker_panels$GBM$gbmap_neftel_reduced) },
  stop("unknown version"))
panel_df <- as.data.frame(panel_df, stringsAsFactors = FALSE)
panel_df$label[!is.na(panel_df$label) & !nzchar(panel_df$label)] <- NA

## 基因名修正：与 run_patient.R 同一套（精确 -> 忽略大小写 -> 别名表；修不回的丢掉并记录）
alias <- c(CYR61 = "CCN1", GPR56 = "ADGRG1", HN1 = "JPT1", PPAP2B = "PLPP3", ERO1L = "ERO1A",
           HMP19 = "NSG2", TMEM206 = "PACC1", HRASLS = "PLAAT1", C8orf4 = "TCIM", LPPR1 = "PLPPR1",
           "Sep-03" = "SEPTIN3", METL7B = "METTL7B",
           FAM129A = "NIBAN1", FAM129C = "NIBAN3", DOPEY2 = "DOP1B", KIAA1551 = "RESF1",
           PALM2 = "PALM2AKAP2", FAM196A = "INSYN2A", FAM19A1 = "TAFA1", FAM19A2 = "TAFA2",
           "KLRC4-KLRK1" = "KLRK1", IARS = "IARS1", GARS = "GARS1", MARS = "MARS1", WARS = "WARS1",
           YARS = "YARS1", KIAA1211 = "CRACD", MARCH1 = "MARCHF1", FAM189A2 = "ENTREP1", CASC1 = "DNAI7",
           TCTEX1D1 = "DYNLT5", WDR78 = "DNAI4", CCDC173 = "CFAP210", SDPR = "CAVIN2", C1orf186 = "RHEX",
           SLC9A3R2 = "NHERF2")
genes <- rownames(cnt_all); lg <- tolower(genes)
fix_one <- function(g) {
  if (g %in% genes) return(g)
  j <- match(tolower(g), lg); if (!is.na(j)) return(genes[j])
  if (g %in% names(alias) && alias[[g]] %in% genes) return(alias[[g]])
  NA_character_
}
new <- vapply(panel_df$marker, fix_one, character(1), USE.NAMES = FALSE)
chg <- !is.na(new) & new != panel_df$marker
cat("renamed:", sum(chg), "\n"); if (any(chg)) print(unique(paste(panel_df$marker[chg], "->", new[chg])))
cat("dropped:", sum(is.na(new)), "of", nrow(panel_df), "\n")

## 覆盖表（方案第 2 节，用本样本的基因名重算）
fine0 <- panel_df[panel_df$type == "fine", ]
cov <- data.frame(category = fine0$category, label = fine0$label, on_panel = !is.na(new[panel_df$type == "fine"]))
cov <- aggregate(on_panel ~ category + label, cov, function(x) sprintf("%d/%d", sum(x), length(x)))
write.csv(cov, paste0("cov_", tag, ".csv"), row.names = FALSE); print(cov)

panel_df$marker <- new
panel_df <- panel_df[!is.na(panel_df$marker), ]
stopifnot(all(panel_df$type %in% c("broad", "fine")))

## label -> 大类（含规则输出的 <category>_unresolved）
fine <- panel_df[panel_df$type == "fine", ]
catmap <- setNames(fine$category, fine$label); catmap <- catmap[!duplicated(names(catmap))]
broad_of <- function(lab) {
  lab <- as.character(lab)
  ifelse(lab == "unknown", "unknown",
    ifelse(grepl("_unresolved$", lab), sub("_unresolved$", "", lab), unname(catmap[lab])))
}

## 跑 CellVoteR（与 GBM-Space 完全相同的调用）
set.seed(seed); t0 <- Sys.time()
out <- run_cv(panel_df, colnames(cnt_all), tag)
rt <- round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)
cat("runtime_min:", rt, "\n")

## 同大类平票规则（包函数）
res <- readRDS(paste0("cv_", tag, "_full.rds"))
lc  <- suppressMessages(load_markers(markers = panel_df))$label_category
tie <- resolve_category_ties(
  consensus        = list(label = out$label, method = out$method),
  label_list       = res$labels,
  method_names     = res$method_names,
  label_category   = lc,
  unassigned_label = "unknown")
out$label_tie  <- as.character(tie$label)
out$method_tie <- as.character(tie$method)
write.csv(out, paste0("cv_", tag, ".csv"), row.names = FALSE)   # 覆盖 run_cv 写的那份，多两列
cat("tie step resolved:", sum(out$method_tie == "Same-category tie"), "of", sum(out$label == "unknown"), "unknown\n")

## 第一层：恶性 / 非恶性（参照 = 论文标签，不是真值）
ref_mal <- md[out$cell, "ref_malignant"] == "malignant"
layer1 <- function(lab, name) {
  b <- broad_of(lab)
  tp <- sum(b == "cancer" & ref_mal); fp <- sum(b == "cancer" & !ref_mal); fn <- sum(b != "cancer" & ref_mal)
  data.frame(sample = smp, version = ver, seed = seed, rule = name,
    n = length(b), n_ref_mal = sum(ref_mal), n_ref_nonmal = sum(!ref_mal),
    ref_mal_called_cancer    = round(tp / (tp + fn), 3),      # 对应 sensitivity
    cancer_calls_ref_mal     = round(tp / (tp + fp), 3),      # 对应 precision
    ref_nonmal_called_cancer = round(fp / sum(!ref_mal), 3),
    ref_mal_unknown    = round(mean(b[ref_mal]  == "unknown"), 3),
    ref_nonmal_unknown = round(mean(b[!ref_mal] == "unknown"), 3),
    ref_mal_normal     = round(mean(b[ref_mal]  == "normal"), 3),
    runtime_min = rt)
}
summ <- rbind(layer1(out$label, "notie"), layer1(out$label_tie, "tie"))
print(summ)
write.csv(summ, paste0("summ_", tag, ".csv"), row.names = FALSE)

## 第二层：参照类型 x label（规则后）
ct2 <- table(ref_type = md[out$cell, "ref_type"], label = out$label_tie)
write.csv(as.data.frame.matrix(ct2), paste0("xtab_type_", tag, ".csv"))
print(ct2)

## 第三层：参照恶性状态 x label（规则后，只看参照恶性细胞）
ct3 <- table(ref_state = md[out$cell[ref_mal], "ref_type"], label = out$label_tie[ref_mal])
write.csv(as.data.frame.matrix(ct3), paste0("xtab_state_", tag, ".csv"))
print(round(prop.table(ct3, 1), 3))

cat("END", format(Sys.time()), "\n")
sink()
