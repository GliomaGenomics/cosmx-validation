# Findings 2026-12-03 晚 · um14 的两项诊断（nomura 名单、只重新打分）和第二个样本 um12

接 `findings-2026-12-03-cosmx-first-run.md`。按 `validation-plan-cosmx-migliozzi.md` 第 10 节（跑之前写定）做。输出在 AIRE `$SCRATCH/cosmx_public/`：`log_cosmx_um14_nomura_s1.txt`、`summ_ / xtab_*_cosmx_um14_nomura_s1.csv`、`rescore_cosmx_um14_s1.txt / .csv`。

## 一句话

nomura 名单在 um14 上把 66.9% 的参照恶性细胞判成 cancer，但几乎全靠一个 RP label，而 RP 同样吃掉了 79.3% 的参照非恶性细胞（T 细胞、cDC、中性粒、小胶质、astrocyte、少突都在内）；被判 cancer 的细胞里参照恶性占 0.733，低于样本本身的恶性比例 0.765，等于没有区分力。只重新打分：把删掉的 AC 基因加回去，一个恶性簇都翻不过来；把 AC 换成 base 的 AC，16 个 m1 恶性簇里翻过来 2 个（2,246 个细胞），m3 一个都没有。um14 上三张名单都分不开恶性与非恶性；v1 比 base 差的部分有一半能用删基因解释，另一半来自 base 的 MES 名单。

## 10.1 nomura（包内 `marker_panels$GBM$nomura`）

- 名单核对：category 只有 cancer、normal、immune、vasculature（broad：immune 1 行、vasculature 2 行）；恶性 OPC 叫 `OPC-Like`、正常叫 `OPC`，不同名。正常名单很长：Astrocyte 323 行（6K 上 184）、Oligodendrocyte 417（223）、IPC 191（124）；恶性名单各 50 行。修回 4 个、丢 1,711 / 3,755。
- 第一层（带规则，与不带一样）：参照恶性被判 cancer **0.669**；被判 cancer 中参照恶性 **0.733**；参照非恶性被判 cancer **0.793**；恶性 → unknown 0.197，恶性 → normal 0.115。规则救回 68 / 4,133。
- 第二层：label 只出现 RP、Astrocyte、Pericyte、Macrophage（个位数）、unknown 和两个 unresolved。RP：MTC 6,989 / 10,038、NEU 1,735、GPM 1,486、PPR 1,073；同时 T 细胞 1,296 / 1,555、cDC 999 / 1,159、中性粒 627 / 733、单核 407 / 472、小胶质 314 / 374、巨噬 153 / 176、astrocyte 136 / 226、少突 132 / 224。没有一个细胞被判 AC、T_cell、Endothelial 或 Oligodendrocyte；vasculature 187 → Pericyte 173。
- 按第 10 节 10.1 的读法，"≥ 0.50 → 天花板不成立"字面上满足。但这条读法只看了恶性一侧，写的时候默认"判成 cancer"意味着区分出了恶性；完整的第一层表明不是：精确度低于基线比例，非恶性 79% 也判 cancer。记为方案读法的缺陷，不改第 10 节原文。结论：nomura 没有推翻 um14 上的"天花板"，它的 cancer 判定是一个几乎所有细胞类型都会拿到的 RP label。
- 未查：RP 为什么在几乎所有簇上赢（6K 上 RP 只剩 18 个基因，短名单；核糖体蛋白基因在所有细胞里都高），以及 T 细胞等为什么进了 other 池。要查用 `diag_cosmx.R` 加 nomura 版本。

## 10.2 只重新打分（`rescore_cosmx.R`）

- m1、m3 的分簇在 v1 和 base 两次运行之间逐细胞相同（22,045 / 22,045），重新打分的前提成立。
- 复现：包算前 100 个 marker 时是和**全部子簇**比（不是只和 other 池子簇比）。按这个做法，A（v1）复现包的赢家和 similarity：m1 16 / 16、m3 6 / 6；D（base）同样 16 / 16、6 / 6。
- 11 个删掉的 AC 基因在 6K 上有 7 个：GPC5、NRG3、NTRK2、RYR3、ADCY2、AQP4、F3。AC 长度（数据里）：A 24、B 31、C 48；Astrocyte 35。
- 恶性过半的簇里、赢家是 cancer label 的细胞数：

| | 簇 / 细胞 | A v1 | B v1 + 7 基因 | C v1 换 base AC | D base |
|---|---|---|---|---|---|
| m1 | 16 / 16,459 | 0 | 0 | 2,246 | 4,531 |
| m3 | 5 / 14,021 | 0 | 0 | 0 | 0 |

- B：AC 命中从 1 到 5 / 24 变成 3 到 7 / 31，Astrocyte 8 到 23 / 35，没有一个簇翻。
- C 翻的两个簇（1_sc1、1_sc4）正是 base 里 AC 赢的两个；1_sc1 的 Astrocyte 只中 8 / 35，是全部恶性簇里最低的。D 多出的 2,285 个细胞来自 base 的 MES 名单赢 3_sc2、3_sc3、5_sc3。
- **对照预测**（第 10 节写定"B 和 C 都翻不过来"）：B 成立；C 部分不成立，翻了 2 / 16 个 m1 簇。预测时把 base 当成整体输了，没有核对 base 在哪几个簇赢。
- 其余 12 个 m1 恶性簇和 m3 全部恶性簇，四种名单下都是 Astrocyte（或 Oligodendrocyte）赢。

## 合起来的读法（只限 um14）

- v1 比 base 差：一半（AC 赢的两个簇）可以用"v1 换掉了 base 的 AC 名单"解释，但不是加回那 11 个基因就能恢复，差别在 base AC 的整张名单；另一半来自 base 的 MES 名单。
- 三张名单都分不开：v1 和 base 是把恶性判成 Astrocyte，nomura 是把几乎所有细胞判成 RP。"RNA marker 投票在 6K 上分不开恶性与 astrocyte"在 um14 上有了第三张名单的佐证，但仍是一个样本，MTC 占恶性 60%。
- 下一步：按第 10 节 10.3 选第二个样本，见下面 um12 一节。

## 写给 Lucy 时要注意

nomura 的结果牵涉 Josh 在 CosMx 上用的名单。这里的数据是公开的 um14，不是 Josh 的样本（他的 Imp2_R 里 RP 只有 135 个细胞），不能直接说明他的结果有问题。按惯例，涉及 Josh 工作的内容写进给 Lucy 的说明之前，先私下和他说。

## um12（第 10 节 10.3 选出的第二个样本）

**怎么选的。** 只读标签表（8 个 6K 样本，恶性细胞中四态占比）：um12 MTC 0.05、um13 0.03、um15 0.06。最低两个（um13、um12）差 0.02 < 0.05，按规则取细胞少的 um12（111,244）。um12 恶性 72,635（GPM 52,255、PPR 15,015、MTC 3,497、NEU 1,868），非恶性 38,609（血管 9,379、T 6,128、单核 5,510、少突 5,171、巨噬 4,249、中性粒 3,461、小胶质 2,799、cDC 1,667、astrocyte 218、OPC 22、神经元 5）。参照恶性比例 0.653。第一次提交因 `cosmx_um12.rds` 未生成而 6 秒失败，补做 `prep_cosmx.R UM12` 后重交。每个版本 61 到 70 分钟，128G。

**第一层（带规则）：**

| | 恶性 → cancer | 判 cancer 中参照恶性 | 非恶性 → cancer | 恶性 → normal | 恶性 → unknown |
|---|---|---|---|---|---|
| v1 | 0.462 | 0.986 | 0.012 | 0.345 | 0.170 |
| base | 0.688 | 0.936 | 0.088 | 0.010 | 0.297 |
| nomura | 0.807 | 0.947 | 0.085 | 0.012 | 0.174 |

三个版本的精确度都远高于基线 0.653，um12 上三张名单都有区分力，与 um14 相反。都没到第 5 节的线（第 5 节在第 10 节中不使用，这里只作参照）。

**第二层要点：**
- v1：恶性 → Astrocyte 24,297（GPM 12,571、PPR 9,222、MTC 1,952、NEU 552），这是 v1 恶性 → normal 0.345 的全部来源；被判 cancer 的是 MES、Hypoxia。非恶性几乎不进 cancer（0.012）。
- base：恶性主要 → MES（GPM 38,506、PPR 9,003），几乎不进 Astrocyte；代价是免疫细胞约 3,200 个 → MES（单核 884、T 975、巨噬 520、中性粒 493、cDC 336）。
- nomura：恶性主要 → RP（GPM 23,954、PPR 10,940）、Hypoxia、MES；非恶性 → RP 约 3,000（单核 750、T 909、巨噬 491、中性粒 430、cDC 274、血管 130），远少于 um14 的 79%。
- 三个版本里都没有 T cell label：T 细胞主要 → Macrophage（v1 2,128、base 1,543、nomura 2,659）或 unknown。免疫第二层的失败与名单无关。
- 真 astrocyte 218 个：v1 → Astrocyte 76、Oligodendrocyte 102；base → Oligodendrocyte 103、unknown 110；nomura → Oligodendrocyte 124、RP 57。数量太少，不读。

**只重新打分（`rescore_cosmx_um12_s1`）：**
- m1、m3 分簇在 v1、base 两次运行间逐细胞相同；A 复现 13 / 13、15 / 15，D 复现 13 / 13、15 / 15。
- 恶性过半的簇、赢家为 cancer 的细胞数：m1（12 簇，74,334）A 40,686、B 40,686、C 74,334、D 74,334；m3（11 簇，61,246）A 33,509、B 33,509、C 61,246、D 61,246。
- Astrocyte 名单在 um12 恶性簇中多数只中 2 到 9 / 35（um14 是 13 到 23）。v1 输掉的簇里，v1 的 AC 中 2 到 4 / 24；换成 base 的 AC 后中 8 到 19 / 48，全部翻成 AC。加回 7 个删掉的基因（B）与 A 完全相同。
- 未查：m3 other_sc6（8,825 个，恶性 0.061）在 C 下由 AC 赢；这批细胞是什么（`rescore_cosmx_um12_s1.csv` 的 top_ref 列）还没看。C 只是假设的名单，不影响实际运行的结果。

## 更正（相对 `findings-2026-12-03-cosmx-first-run.md`）

1. 第一份 findings 的"一句话"和 7.2 说 v1 的 AC 输"因为 v1 删掉的正是这批基因"。不成立：在 um14 和 um12 上，把删掉的基因加回去（B）都与 v1 原样完全相同。v1 与 base 的差别来自整张 AC 名单（v1 的 AC 源自 Nomura，base 的 AC 源自 Neftel），不是 11-12 那 11 个基因。
2. 第一份 findings 7.5 的"RNA marker 投票在靶向 panel 上的天花板"只在 um14 成立。um12（GPM 为主）上三张名单都有区分力（精确度 0.94 到 0.99）。更准确的说法：在 6K 上，恶性细胞的前 100 个 marker 是不是一张星形胶质细胞名单，取决于肿瘤构成；是的时候（um14，MTC 为主），三张名单都分不开；不是的时候（um12，GPM 为主），名单之间的差别就是 AC 样恶性细胞去 Astrocyte（v1）还是免疫细胞去 MES / RP（base、nomura）。

## 两个样本合起来（仍只有两个样本）

- 在两个样本上，v1 都是非恶性 → cancer 最少的版本（um14 0.000、um12 0.012），也是恶性 → normal 最多的版本（0.887、0.345），后者全是 Astrocyte。这与 v1 在 GBM-Space 上的设计取向一致：压住正常细胞被判恶性，代价落在 AC 样恶性细胞上；在 CosMx 上这个代价大得多。
- base 和 nomura 在 um12 上恶性 → cancer 更高，代价是 8 到 9% 的非恶性（主要是免疫细胞）被判 cancer。在 um14 上 nomura 的 RP 吞掉几乎所有细胞。
- 正常 astrocyte 一侧在 um12 和 um14 上都看不到（218、226 个）。v1 唯一的设计收益恰在这一侧，要检验它需要正常脑细胞多的样本：um13（astrocyte 8,603、神经元 8,377、OPC 3,054，183,838 个细胞）。加不加 um13 要先写进方案的新一节。
