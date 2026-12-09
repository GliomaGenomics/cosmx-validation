# 公开 CosMx 数据验证方案（Migliozzi et al. 2025, Cancer Cell）

写于 2026-12-02，跑任何 CellVoteR 之前。目的：按 Lucy 11-24 的要求，把 CellVoteR v2（v1 名单 + 同大类平票规则）用到已发表的 CosMx GBM 数据上，与论文自己的注释比较，作为 CellVoteR 论文的外部验证。方案先写定，再跑；看了结果想改的，记为新一节，不改正文。

背景：Lucy 11-24 邮件；11-26 组会（Josh 把这项交接给我）；`findings-2026-11-24-cellvoter-package-check.md`；CellVoteR PR #7 已于 11-30 合并。

---

## 1. 数据（12-02 从 Zenodo 核实，doi 10.5281/zenodo.16876764）

**逐细胞标签**：`mData_CosMx1k_CosMx6k.RData`（512 MB），一张表 2,772,505 行 × 12 列，16 个样本。用到的列：

| 列 | 内容 |
|---|---|
| `Sample_ID`、`FOV_ID`、`Cell_ID` | 样本、FOV、细胞号（格式 `细胞号_FOV号`，与表达矩阵的 cells.tsv 一致） |
| `cellType` | 恶性细胞 = 四个 Garofano 状态 GPM / PPR / MTC / NEU（另 14 个 `tumor_unclassified`）；非恶性 = vasculature、Microglia、oligodendrocyte、Tcells、Macrophage、cDC、Monocyte、Neutrophil、astrocytes、neurons、OPC、neuron |
| 其余 | 髓系细分打分、四个状态的 simplicity 分数、空间模式。本方案不用 |

没有单独的恶性/非恶性列。**派生规则**：`cellType ∈ {GPM, PPR, MTC, NEU, tumor_unclassified}` 为恶性（2,170,580），其余为非恶性（601,925）。`neurons`（28,304）和 `neuron`（2,929）合并为一类，原因不明，记下。

**表达矩阵**：`spatial_transcriptomics.zip`（5.7 GB），每样本一个子 zip，内含 `matrix.mtx`（整数计数）、`genes.tsv`、`cells.tsv`、`coordinates.tsv`。mHP.zip、PDX.zip 是小鼠和异种移植，不用。

**样本**：

| panel | 样本 | 细胞数 | FOV |
|---|---|---|---|
| 1K（986 基因） | UM01、UM02、UM03、UM04、UM05、UM06-P、UM06-R、UM07-R | 6,049 到 104,925，合计约 34.5 万 | 13 到 25 |
| 6K（6,175 基因） | um08、um09、um10、um11、um12、um13、um14、um15 | 22,045 到 668,041，合计约 243 万 | 61 到 548 |

**论文怎么打的标签**（STAR Methods，12-02 读）：恶性/非恶性 = Louvain 聚类 + SCEVAN 从 RNA 推的拷贝数 + 已知 marker，再以非恶性细胞为参照重算拷贝数；恶性状态 = ssGSEA 打 Garofano 四态的分，取最确定的三分之一做种子，标签扩散到其余细胞（代码仓库 lucgar/CosMxGBM 只有这一步）。

**这些标签的性质，写进论文时要如实说**：
- 不是 DNA 真值。1K/6K 靶向 panel 上从 RNA 推的拷贝数，11-11 在 Pre22_P 上试过，阴性对照不过。两边判得不一样的细胞，说不清谁对。所以报的是**与已发表注释的一致性**，不是准确率。
- 非恶性类型的标签用了 marker 基因，和 CellVoteR 的名单部分重合，这一层不算完全独立的证据。恶性/非恶性那一层有拷贝数参与，独立性较好。

## 2. 1K 样本的处理（先定）

v1 名单在两种 panel 上的覆盖（12-02，只做大小写匹配，别名表未套，AIRE 上要重算一遍）：

| 名单 | 总数 | 1K | 6K |
|---|---|---|---|
| AC | 39 | 5 | 24 |
| GPC | 45 | 1 | 23 |
| OPC（恶性） | 50 | 2 | 28 |
| NPC | 50 | 5 | 32 |
| MES | 50 | 8 | 34 |
| Hypoxia | 50 | 6 | 34 |
| Cell cycle | 50 | 3 | 21 |
| Cilia | 50 | 0 | 5 |
| Stress | 96 | 8 | 53 |
| Astrocyte | 50 | 17 | 35 |
| Neuron | 74 | 5 | 47 |
| OPC normal | 41 | 5 | 26 |
| Oligodendrocyte | 50 | 6 | 33 |
| Radial glial | 50 | 15 | 36 |
| 免疫 8 张 | 183 | 77 | 145 |
| 血管 2 张 | 100 | 59 | 84 |
| 合计 | 1,028 | 222 | 660 |

**决定**：主分析只用 8 个 6K 样本。1K 上恶性名单几乎为空（GPC 1 个、OPC 2 个、Cilia 0 个），判恶性状态没有意义，恶性/正常也没有把握。1K 样本在论文里用这张表说明为什么不用。若时间允许，1K 只做第 4 节的第一层（恶性/非恶性）作为补充，明确标注覆盖率；这一条是可选项，不进主结果。

6K 上 Cilia 只剩 5 个基因，这张名单在 CosMx 上等于不存在；记为已知限制，不删不改。

## 3. 版本

固定三个，不加：

| 版本 | 定义 | 作用 |
|---|---|---|
| **v2** | `marker_panels$GBM$GBM_RNA_reference_panel_v1` + `resolve_category_ties()` | 主结果 |
| v2 不带规则 | 同名单，只到 `resolve_consensus_labels()` | 看平票规则在 CosMx 上的作用 |
| base | `marker_panels$GBM$gbmap_neftel_reduced`，不带规则 | "之前"的 CellVoteR；Lucy 说 v2 的结果会不一样，这是对照 |

Josh 在 CosMx 上用过的 `nomura_ref_6k`（83 label）不跑：来源不清（11-10），和包里的名单不是一套，放进来说不清是什么的对照。

参数：包默认（`build_broad_marker_config` 默认、`default_threshold = 0.25`、`prepare_sce` 默认）。不调参。基因名按"精确 → 忽略大小写 → 别名表"三步修正，修不回的丢掉并写日志，三个版本同一规则。

## 4. 比较的三层

每一层都按样本报，汇总报 8 个样本的中位数和范围，不合并成一个数。论文的标签作参照（reference），不叫 truth。

**第一层：恶性 / 非恶性。** 每样本一张 2×2（参照：恶性 / 非恶性；CellVoteR：cancer 类含 `cancer_unresolved` / 非 cancer 的已命名类 / unknown）。报：
- 参照恶性细胞中被判 cancer 的比例（对应以前的 sensitivity）
- 被判 cancer 的细胞中参照也是恶性的比例（对应 precision）
- 参照非恶性细胞中被判 cancer 的比例
- 两边各自的 unknown 比例

**第二层：非恶性细胞类型。** 参照类型 × CellVoteR label 的交叉表。事先定的对应：

| 参照 | 对应的 v1 label |
|---|---|
| vasculature | Endothelial、Mural cell |
| Microglia | Microglia |
| Macrophage | Macrophage |
| Monocyte | Monocyte |
| Tcells | T cell |
| cDC | DC |
| Neutrophil | **无对应**（v1 没有中性粒细胞名单；预期落到 unknown 或其他免疫 label，如实报，记为已知缺口） |
| oligodendrocyte | Oligodendrocyte |
| astrocytes | Astrocyte |
| neurons + neuron | Neuron |
| OPC | OPC normal |

报每个参照类型落在对应 label 的比例，以及它最常落到的其他 label（前三个）。

**第三层：恶性状态。** 参照 GPM / PPR / MTC / NEU × CellVoteR 的 Nomura 状态（AC、GPC、OPC、NPC、MES、Hypoxia、Cell cycle、Cilia、Stress、cancer_unresolved）交叉表，按行归一化。两套分类不一一对应，只描述，不打分。**事先写下的预期**（按两套状态的定义，不是判定标准）：GPM 偏向 MES / Hypoxia；NEU 偏向 NPC；PPR 偏向 Cell cycle / OPC / GPC；MTC 没有明显对应。结果与预期不符时如实报，不改对应。

## 5. 事先写定的"复现"标准

论文要说的是 CellVoteR 能复现（或超过）已发表注释。超过没法证明（没有真值），复现按下面判：

- 第一层，8 个样本中位数：参照恶性细胞被判 cancer ≥ 0.90；参照非恶性细胞被判 cancer ≤ 0.10；被判 cancer 的细胞参照也是恶性 ≥ 0.90。
- 第二层：Microglia、Macrophage、Tcells、oligodendrocyte、vasculature 五类，落在对应 label 的比例中位数 ≥ 0.70。astrocytes、neurons、OPC 三类只报，不设线（报告第 8 节的三条限制正是这三类）。
- v2 对 base：第一层三个数每个样本都不差于 base（差 ≤ 0.02 算不差）。
- 任一条不满足：按样本分析失败在哪，如实写，不回头调名单。调名单是另一轮，不是本轮验证。

## 6. 运行单位与资源

- 按样本单跑。um14（22,045）先跑，确认格式、内存、时间；再 um15（67,554）；按这两点外推 um08 到 um10（50 到 67 万细胞）。GBM-Space 的 AT15（19.2 万）用 128G 跑了 2.4 小时；67 万细胞可能超出单节点内存。若超出，按 FOV 把样本切成每块约 10 万细胞的连续块分别跑，块的划分写进本文件，结果按样本汇总。切块会影响聚类，记为限制。
- 种子固定一个；um14、um15 各加一个种子看稳定性。
- 每次输出沿用 GBM-Space 的格式：`cv_cosmx_<sample>_<version>_s<seed>.csv`（逐细胞，含四个方法的票）、`_full.rds`、`summ_*.csv`、`xtab_*.csv`、`log_*.txt`。存 `$SCRATCH/cosmx_public/`。

## 7. 数据到 AIRE 的步骤

1. 登录节点下载 `mData_CosMx1k_CosMx6k.RData` 和 `spatial_transcriptomics.zip` 到 `$SCRATCH/cosmx_public/`（登录节点有外网，计算节点没有）。
2. 解压 8 个 6K 子 zip；每个样本读 mtx 成稀疏矩阵，和元数据表按 `Sample_ID` + `Cell_ID` 对上，存 `cosmx_<sample>.rds`。核对：细胞数与元数据表一致，`cells.tsv` 的 ID 全部能在元数据里找到。
3. 用 AIRE 上的 6K 基因表重算第 2 节的覆盖，套上别名表，替换表中的数字。
4. 按第 6 节顺序跑。

## 8. 与 Josh 的关系

数据和标签都公开，不依赖他。向他要的只有两件，都不是必需：他在 AIRE 上有没有已整理的对象；他原打算做的比较。拿到就对照一下，没有就按本方案走。

## 9. 适用范围与已知限制（写进论文的）

1. 参照不是真值，报一致性。
2. 非恶性类型的参照标签用了 marker，这一层不完全独立。
3. 只用 6K 样本；1K 覆盖不足（第 2 节表）。
4. Cilia 名单在 6K 上只剩 5 个基因；Neutrophil 没有对应名单。
5. 名单在 10x 核数据上推导，CosMx 是全细胞成像数据，约三分之一恶性名单基因不在 6K 上。
6. 大样本若切块，聚类受影响。

---

## 10. 12-03 晚加的诊断（看过 um14 结果之后写，跑之前写定；第 1 到 9 节不改）

**为什么加。** um14 上 v1 判出 cancer 0.000、base 0.041（`findings-2026-12-03-cosmx-first-run.md`）。findings 的结论是"RNA marker 投票在靶向 panel 上的天花板"，但它只有一个样本、两张名单，两张都出自 Neftel 一支。组里在 CosMx 上实际用的名单（Josh 的 `nomura_ref_6k` 按 `Broad_Cell_Type` 合并，11-09 findings 第 6 节第 1 条：等于包内 `marker_panels$GBM$nomura`）第 3 节排除了，没跑。"天花板"和"v1 删掉了关键基因"两种解释现在分不开。本节的结果只用于判断原因和写给 Lucy 的说明，不算验证结果，第 5 节的标准不在本节使用，也不产生新名单版本。

**10.1 um14 × nomura。** 版本：包内 `marker_panels$GBM$nomura`，参数、基因名修正、平票规则与第 3 节相同（`run_cosmx.R` 加一个 `nomura` 分支）。跑之前先核对这张名单的 category 列只有 broad、cancer、normal、immune、vasculature 这几类，以及哪些 label 算 cancer；不符就停下来记录，不改名单。读法（只看第一层"参照恶性被判 cancer"，带规则那一行）：
- ≥ 0.50：um14 上"天花板"不成立。原因在 v1 和 base 两张名单，说明里写"v1 在 CosMx 上不如组里现有的名单"。
- ≤ 0.10：三张名单都失败，um14 上"天花板"成立。
- 之间：如实报，用 `diag_cosmx.R`（加 nomura 版本）看是哪些簇判对了。
- 不做方向预测。记下 nomura 的 Astrocyte 名单在数据里的基因数，similarity 的分母对结果有影响（11-03、12-03 第 7.3 节）。
- 限制：um14 正常脑细胞很少（astrocyte 226、OPC 52、神经元 23），nomura 即使判对恶性，也说明不了它能否保住正常 astrocyte。参照非恶性被判 cancer 和 astrocytes 一行如实报。

**10.2 只重新打分、不重新聚类（`rescore_cosmx.R`）。** 只用 m1、m3 两条全基因轨道，先检查它们的簇在 v1 和 base 两次运行之间是否相同。对 other 池的每个子簇，用与包相同的参数重算前 100 个 marker，对四组名单做 Fisher 检验：
- A：v1 原样。必须复现包的赢家和 similarity；复现不了，B、C 不用。
- B：v1，AC 加回 11-12 删掉的 11 个基因（GPC5、NRG3、NEBL、NTRK2、ITPKB、RYR3、DPP10、ADCY2、AQP4、F3、ARHGEF4 中在数据里的）。
- C：v1，AC 换成 base 的 AC。
- D：base 原样，复现 base 那次运行。
- 报：恶性细胞过半的簇里，赢家是 cancer label 的细胞数，按变体分列。
- **事先写下的预测**：B 和 C 都翻不过来。依据：诊断里 Astrocyte 在恶性簇中 14 到 23 / 35，v1 的 AC 中 1 到 5 / 24；加回的 11 个里已知 NTRK2、AQP4、F3 在前 100 里，B 的 AC 约 4 到 8 / 27 到 35，similarity 约 0.2；C 就是 base 的 AC，base 那次运行已经输了。预测成立 = "v1 删基因"能解释 v1 比 base 差，但解释不了 base 也失败。
- 限制：m2、m4 的簇依赖名单，不能这样推；四票合起来会怎样也推不出来。本节只说明机制，不是名单提案。

**10.3 第二个 6K 样本。** 先只读标签表，列出 um08 到 um15 恶性细胞中 GPM / PPR / MTC / NEU 的占比和正常脑细胞数，再按下面的规则定样本，不看任何 CellVoteR 结果：在 um12、um13、um15（细胞数 ≤ 20 万，内存可控）中取恶性细胞里 MTC 占比最低的一个；最低两个差 < 0.05 时取细胞少的。跑 v1、base；10.1 若信息量足，加 nomura。内存：um15 用 64G，um12、um13 用 128G、12 小时。

**10.4 不变的。** 第 5 节的标准不用；名单不改；大样本（um08 到 um11）不跑；本节结果写进 findings 和给 Lucy 的一页说明。

---

## 11. 其余 6 个 6K 样本一次跑完，一次汇总（12-03 晚写，跑之前写定）

**为什么。** 第 10 节按样本逐个跑、逐个解读，每多一个样本结论就改一次（um12 推翻了 um14 上"天花板"的说法）。改为：剩下的 um08、um09、um10、um11、um13、um15 一次全部跑完，8 个样本出齐后只读一次汇总表。跑完之前不看单个样本、不改方案、不加版本。

**跑什么。** 每个样本 × v1、base、nomura 三个版本（base、v1 同第 3 节；nomura 同 10.1），种子 1；规则同第 3 节，每次运行同时得到不带规则和带规则两行。v1 和 base 都完成的单位再跑 `rescore_cosmx.R`（10.2 的四个变体）。参数、基因名修正与前面完全相同。

**切块（第 6 节写过的做法，这里定具体规则）。** 细胞数 ≥ 150,000 的样本按 FOV 编号排序，切成 ceiling(n / 100,000) 块，每块是连续的 FOV，块边界放在使各块细胞数尽量相等的 FOV 之间。划分写进 `chunks_<sample>.csv`。预计：um08 6 块、um09 6 块、um10 7 块、um11 4 块、um13 2 块；um15 不切。每块单独跑 CellVoteR（各自聚类），逐细胞结果合并回样本后再算指标。切块影响聚类，记为限制（第 9 节第 6 条）。um12、um14 已跑过，不重跑。

**汇总（`summarise_cosmx.R`，8 个样本）。** 第一层（每样本 × 版本 × 规则，加基线比例和恶性 → Astrocyte）；正常脑细胞四类（astrocytes、neurons、OPC、oligodendrocyte）在三个版本下去 cancer、unknown 的比例和前三个 label；v1 + 规则的第二层对应表；重新打分的 A/B/C/D；最后按第 5 节原文判 v2 是否"复现"。第 5 节在这里恢复使用：这是本方案原定的验证，8 个样本出齐才判。

**事先写下的预测**（不是标准，用来对照）：
1. 第 5 节：v2 第一层"参照恶性被判 cancer"的中位数 < 0.90（um14 0.000、um12 0.462）；第二层 Tcells < 0.70（um12、um14 都没有 T cell label）。
2. 构成：v1 下"恶性 → Astrocyte"um14 最高；MTC 占比 ≤ 0.22 的样本在 0.1 到 0.5 之间。
3. 正常一侧：astrocyte ≥ 1,000 个的样本（um08、um09、um10、um13）里，参照 astrocytes 被判 cancer 的比例，v1 在三个版本中最低。这是 v1 唯一的设计收益，第一次有足够的细胞检验。

**资源。** 准备：每样本一个作业，192G、3 小时。运行：每单位约 10 万细胞，128G、8 小时上限（um12 11 万细胞 61 到 70 分钟）。约 26 个单位 × 3 版本 = 78 个作业，加 26 个重新打分。

---

## 12. 向 Lucy 汇报前的诊断：路 (a) 和路 (b) 能做的部分（12-04 写，跑之前写定）

**为什么。** 8 个样本的结果（`findings-2026-12-04-cosmx-all-samples.md`）给出三条路，哪条走要 Lucy 定。本节做的是每条路前面不需要她点头的部分，让她选的时候手里有数字。第 5 节的判定已经做完，本节不改它。本节只用种子 1，v1 那次运行的簇；12.1 是唯一的新运行。

**12.1 v1ac：v1 的 AC 换成 Neftel reduced 的 AC，其余不动。** 这是路 (a) 的第一步，也是 12-03 到 12-04 重新打分（变体 C）的完整投票版。8 个样本按第 11 节同样方式跑，带规则。读法：和 v1、base 并排看第一层三个数、恶性 → Astrocyte，以及正常脑细胞多的 4 个样本（um08、um09、um10、um13）里 astrocytes / neurons / OPC 被判 cancer 的比例。这是在验证数据上改名单，不算验证；若有用，要么另找数据验证，要么论文里只说一致性。**预测**：参照恶性 → cancer 中位数升到 0.5 以上（变体 C 在恶性过半的簇里拿到 70% 左右）；4 个样本里 astrocytes → cancer 不超过 0.10（base 用同一张 AC，是 0 到 0.096）；um14 仍接近 0。

**12.2 两张 AC 名单在 6K 上的检出率（`diag_ac.R`）。** 对 v1 的 AC（源自 Nomura）、Neftel 的 AC、两张 Astrocyte 名单里的每个基因，算它在参照恶性细胞（总体和四个状态）、astrocytes、少突、神经元、OPC、免疫细胞里的检出率和平均计数，8 个样本按细胞数加权合并。读法：解释 Neftel AC 为什么赢（基因在恶性细胞里检出高），以及它和 Astrocyte 名单共享多少高检出基因。**预测**：Neftel AC 在恶性细胞里检出率中位数高于 v1 AC；Neftel AC 里检出 ≥ 0.5 的基因多数在 astrocytes 里检出同样高。

**12.3 起名一步的替代打分（`diag_naming.R`，只重新打分）。** m1、m3 的 other 池每簇：三套 marker（any = 包的做法；some = `pval.type = "some"`；filt = any 去掉"普遍 marker"，定义为在该轨道至少一半的簇的前 100 里都出现的基因）× 两套名单（v1、base）× 三种打分（fisher = 包的做法；hits = 命中数；jacc = Jaccard）。报每样本恶性过半的簇里 cancer 赢的细胞比例。**预测**：对 v1 名单，三种打分、三套 marker 都翻不过 um14（AC 命中 1 到 5 对 Astrocyte 14 到 23，不是归一化的问题）；对 base 名单，hits 比 fisher 多翻一些簇（命中数相当时 fisher 偏向短名单）。普遍 marker 里会有 COX1、COX2、UBB、TMSB4X。

**12.4 第一层粗分的串扰（`diag_pools.R`）。** 四条轨道上参照恶性细胞落在 immune / vasculature 池的比例；PTPRC、CDH5、VWF 在参照恶性 / 免疫 / 血管细胞里的检出率；带规则后仍 unknown 的参照恶性细胞，四票跨了几个大类。**预测**：m3、m4（单细胞门槛）比 m1、m2 把更多恶性细胞分进 immune / vasculature；PTPRC 在参照恶性细胞里检出 > 0.10；仍 unknown 的恶性细胞多数是两个大类的平票。

**12.5 免疫池（`diag_naming.R` 顺带）。** 免疫池每簇：v1 的 8 张免疫名单各命中多少、谁赢、簇里 T 细胞占比。读法：T 细胞为主的簇是输给谁、输在命中还是名单长度。不做预测。

**12.6 种子。** um14、um15 用种子 2 跑 v1、base（第 6 节原定）。读法：第一层三个数两种子差 > 0.05 则记为不稳定。

**12.7 不变的。** 第 5 节判定不改；除 v1ac 外不加版本；nomura 不再跑；结果写进一份 findings，并作为给 Lucy 的说明的附表。
