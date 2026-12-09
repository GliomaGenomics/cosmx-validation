# Findings 2026-12-03 · 公开 CosMx 数据（Migliozzi 2025）第一次运行：um14

方案：`validation-plan-cosmx-migliozzi.md`。数据和脚本在 AIRE `$SCRATCH/cosmx_public/`（`prep_cosmx.R`、`run_cosmx.R`、`run_cosmx.sbatch`、`diag_cosmx.R`）。

注（12-04 更正）：本文"一句话"和 7.2 里"v1 的 AC 只中 2 到 5 个，因为 v1 删掉的正是这批基因"的解释不成立，把删掉的基因加回去结果不变，差别是整张 AC 名单（见 `findings-2026-12-03-cosmx-nomura-rescore.md` 更正一节）；7.5 的"天花板"只在 um14 成立（见 `findings-2026-12-04-cosmx-all-samples.md`）。原文保留如下。

## 一句话

v1 名单在 um14（6K panel，22,045 细胞）上**一个恶性细胞都没判成 cancer**，恶性细胞 84 到 90% 判 Astrocyte；base（gbmap_neftel_reduced）判出 4.1%，其余 68% Astrocyte。两版都失败，v1 更甚。诊断（第 8 节）：6K 上恶性簇的前 100 个 marker 基因本身就是一张星形胶质细胞名单（Astrocyte 35 个基因中 14 到 23 个在内），v1 的 AC 名单只中 2 到 5 个，因为 v1 删掉的正是这批基因；base 的 AC 中 16 到 18 个却因名单长（48）相似度仍输给 Astrocyte（35）。这是 RNA marker 投票在靶向 panel 上的结构性天花板，与 10 月底的 M3 是同一个问题换了平台。方案第 5 节的标准不用算；大样本不跑；下一步是写一页说明和 Lucy 当面谈。

## 1. 数据到位

- Zenodo 两个文件下到 `$SCRATCH/cosmx_public/`：标签表 `mData_CosMx1k_CosMx6k.RData`（2,772,505 行，16 样本，数字与 12-02 在本地看到的一致）；`spatial_transcriptomics.zip`（5,662,146,881 字节）。AIRE 的 `unzip` 处理不了超过 4 GB 的 zip，用 Python `zipfile` 解；子包在 `data_deposit_cosmx_paper/UM08.zip` 等（大写），内层目录小写 `um14/`。
- 每样本四个文件：`matrix.mtx`（**细胞 × 基因**，与 10x 相反，要转置）、`genes.tsv`、`cells.tsv`（`um14_1_14` 格式，与标签表 `Cell_ID` 完全一致）、`coordinates.tsv`。
- 标签表是 tibble，不支持按行名取行；`prep_cosmx.R` 和 `run_cosmx.R` 里都转成普通 data.frame（第一次跑指标全 NA 就是这个原因）。
- `prep_cosmx.R UM14`：22,045 个细胞全部对上；恶性 16,864（MTC 10,038、NEU 2,517、GPM 2,417、PPR 1,892），非恶性 5,181（T 1,555、cDC 1,159、中性粒 733、单核 472、小胶质 374、astrocyte 226、少突 224、血管 187、巨噬 176、OPC 52、神经元 23）。

## 2. 名单覆盖（6K，用 um14 基因名重算，套别名表）

修回 3 个（WARS、YARS、SDPR），丢 365 / 1,031。按名单：AC 24/39、GPC 23/45、OPC 28/50、NPC 32/50、MES 34/50、Hypoxia 34/50、Cell cycle 21/50、Cilia 5/50、Stress 55/96；Astrocyte 35/50、Neuron 47/74、OPC normal 26/41、Oligodendrocyte 33/50、Radial glial 36/50；免疫各名单大多 80% 以上；Endothelial 41/50、Mural 43/50。与 12-02 本地算的一致。

## 3. v1 + 规则（`cosmx_um14_v1_s1`，6.1 分钟，64G）

第一层：参照恶性被判 cancer **0.000**；参照非恶性被判 cancer 0.000；恶性 → unknown 0.094，恶性 → normal 0.887。规则救回 69 / 4,186 unknown（unknown 几乎全是跨池平票）。

第二层（参照类型 × label）：
- GPM / MTC / NEU / PPR 四个状态各 84 到 90% → Astrocyte，其余 → unknown；**没有任何 cancer 类 label 出现**。
- 少突 224 → Astrocyte 188；神经元 23 → 20；OPC 52 → 41；astrocyte 226 → 207。整个 other 池归 Astrocyte。
- 免疫池：T 细胞 1,555 → T cell 0、Microglia 481、unknown 829；cDC、中性粒、单核大半 → Microglia 或 unknown。非恶性 → unknown 0.49。
- 血管池正常：vasculature 187 → Endothelial 34、Mural 71、unknown 54。

打分表（`_full.rds` 的 `full_output$<method>$scores`，列：cluster_name、marker_set_name、fisher_p、similarity = 前 100 个 marker 与名单的重合比例）：四个方法的恶性簇全部由 Astrocyte 赢，similarity 0.40 到 0.83。AC 只在 method_3 的 other_sc4 赢一次，similarity 0.08（2 个基因）。簇很少：各方法 12 到 23 个（含免疫、血管）。

## 4. base（`cosmx_um14_base_s1`，9.1 分钟）

第一层：参照恶性被判 cancer **0.041**（precision 0.848），非恶性被判 cancer 0.024，恶性 → unknown 0.269，恶性 → normal 0.679。
第二层：MTC 10,038 → Astrocyte 7,151、unknown 2,467、MES 317、AC 22；GPM → Astrocyte 1,350、MES 219；免疫池同 v1。
打分表：method_1 里 AC 赢 1_sc1（0.25）、1_sc4（0.33），MES 赢 3_sc2、3_sc3、5_sc3（0.23 到 0.28）；method_2 里 AC 赢 1_sc1（0.40）、MES 赢两个（0.45、0.53）；其余仍是 Astrocyte 0.49 到 0.83。

## 5. 起名一步怎么算（读包代码）

- 每簇取前 100 个 marker：`scran::findMarkers`，Wilcoxon，只取上调，`pval.type = "any"`（对任一其他簇上调即算），`min.prop = 0.25`，按 FDR 再按 AUC 排序；`extract_top_markers` 取 FDR ≤ 0.05 且 AUC ≥ 0.6 的，不足 100 用后面的补足。
- 对每张名单做 Fisher 检验，背景 = 数据里检测到的全部基因（6K 上 6,175 个）；similarity = 重合数 / 名单在数据里的基因数。按 Fisher p 取最小的名单。
- `metadata(sce)` 只存第一层粗簇的 marker 表；子簇（`1_sc1`、`other_sc1`）的 marker 用同参数可重算（`diag_cosmx.R`）。

## 6. 对验证的含义（诊断前写的，诊断后仍成立）

- 这是报告第 8 节第 5 条（"CosMx 要单独验证"）的实证，而且比预期严重：v1 在核数据上的改进没有带到 CosMx，在 CosMx 上反而不如 base。
- 平票规则在这里无关（unknown 多为跨池平票）。问题在起名一步的输入，由平台决定。
- Josh 的 Pre22_P 用 Nomura 名单能判出恶性（11-11），可能因为 Nomura 恶性名单含大量高表达胶质基因（与 11-09 IPC 并集的观察同向）。
- 大样本（um08 到 um10，50 到 67 万细胞）暂不跑。

## 7. 诊断（`diag_cosmx.R`，um14，v1 和 base，轨道 m1 和 m3；输出 `diag_cosmx_um14_<ver>_s1_<track>.txt`）

对每个子簇重算前 100 个 marker（同参数），逐名单数重合，并列参照状态构成。

**7.1 恶性簇的 top marker 是胶质基因。** 每个恶性簇（MTC 为主，混 GPM / PPR / NEU）的前 20 个 marker：GFAP、CLU、CST3、AQP4、SPARCL1、AGT、ATP1A2、S100B、GLUL、NTRK2、MT3、AQP1、CHI3L1，外加 COX1、COX2、TMSB4X、UBB、NDUFA3 等管家基因。Astrocyte 名单在每个恶性簇中 14 到 23 个，几乎同一组：SPARCL1 CPE ALDOC CLU SLC1A3 AQP4 ATP1A2 GLUL NTRK2 SERPINA3 AGT GPM6A ITM2C IGFBP7 CST3 S100B TUBB2B GPM6B。

**7.2 v1 的 cancer 名单在前 100 里几乎没有。** AC（6K 上 24 个）中 1 到 5：GFAP、CD44、LRIG1、NEAT1、ASTN2。GPC 0 到 3，OPC 0 到 1，NPC 0 到 2，MES 1 到 5（GAP43、CHI3L1、CLIC4、CD44、MAP1B），Hypoxia 只在 GPM 为主的 5_sc3 中 8 个（VEGFA、NDRG1、HILPDA、IGFBP5、PLOD2、PGK1、PFKP、PAM）。11-12 从 AC 删掉的 11 个基因里，NTRK2、AQP4、F3 都在恶性簇的前 100 里。

**7.3 base 的 AC 中得多，但相似度输。** base 的 AC（6K 上 46 到 48 个）每个恶性簇中 16 到 18 个：CST3 S100B SLC1A3 MT3 SPARCL1 GFAP BCAN PON2 GATM RAMP1 AQP4 DBI PTPRZ1 CLU ATP1A2 S100A16 AGT GPM6B，和 Astrocyte 中的是同一批加几个。但 17/48 = 0.35 对 Astrocyte 17/35 = 0.49，Fisher p 也跟着差，所以多数簇还是 Astrocyte 赢。MES（96 个）中 17 到 28，0.23 左右，只在 GPM 为主的 5_sc3（28 个，含 HILPDA、NDRG1、SLC2A1、LDHA、PGK1 等缺氧基因）和 3_sc1 到 3_sc3（23 个）赢。与 11-03 "命中数相当时短名单占优"同一条规律。

**7.4 第一层粗分在 CosMx 上把恶性细胞分进免疫和血管池（m3、m4，单细胞门槛）。** `immune_sc3` 820 个里 489 个 MTC，`immune_sc4` 483 里 307 MTC；`vasculature_sc1` 687 里 472 MTC，`vasculature_sc4` 258 里 152 MTC。它们的 top marker 以 PTPRC 或 CDH5 / VWF 开头，后面全是胶质基因：分割串入邻近细胞的 PTPRC / CDH5 / VWF，过了 0.25 的门槛。这些细胞在投票时跨池平票 → unknown，是恶性 unknown 的来源之一，与名单无关。

**7.5 结论。** 在 6K CosMx 上，对 AC 样 / MTC 为主的肿瘤，按 marker 起名在结构上分不开恶性胶质细胞和星形胶质细胞：区分它们的基因要么不在 panel 上，要么被 v1 删了；留在 panel 上、恶性细胞高表达的，恰是两者共有的那批。论文自己也不靠 marker 判恶性（SCEVAN 推拷贝数）。这不是 v1 独有的失败，是 RNA marker 投票在靶向 panel 上的天花板；v1 使它更明显，base 也没好多少。

## 8. 三条路（都要 Lucy 定）

- (a) 为 CosMx 另做一版名单，以公开数据的标签为参照推导。那不再是验证，是第二轮推导，而且参照不是真值。
- (b) 改 CellVoteR 起名一步：similarity 不除以名单长度、第一层门槛、marker 选法（`pval.type`、管家基因过滤）。Shoaib 的代码；改了 GBM-Space 的结果也要重跑。
- (c) 把 CosMx 写成论文里的"限制"：v2 在靶向 panel 上失效的证据和机制，验证只报 GBM-Space。
倾向先把 (c) 的事实写清楚，当面和 Lucy 谈要不要走 (a) 或 (b)。

## 9. 下一步（12-04）

写一页给 Lucy 的说明（事实、机制、三条路），当面谈。大样本不跑。
