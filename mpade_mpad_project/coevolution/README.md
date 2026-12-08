# MpaDE / MpaD 共进化分析

2026-12-08：已导入12月4日冻结结果，并完成复算包验收、完整MSA/权重复核、四体系表和结构叠合。**广义真菌P450背景可用于探索性比较；MpaD证据限定集仍为HOLD，DCA仍未确认收敛。**

| 数据集 | N × L | Neff | Neff/L | 判定 |
| --- | ---: | ---: | ---: | --- |
| refseq_default | 8 × 445 | 3.000000 | 0.00674157 | HOLD |
| reviewed_union | 14 × 446 | 5.285714 | 0.01185138 | HOLD |
| fungal_p450_background | 480 × 437 | 191.992903 | 0.43934303 | GO |

广义背景的两方法Top20/50/100交集为5/12/29；12对冻结Top50共识全部在复算中重现。AF v6中有7/12对预测接触；各方法自身Top50分别为MIp 12/50、DCA 24/50。这些分母分别报告。

- [本轮报告、图件、独立验证与复现命令](replay_integration_20261208/README.md)
- [四体系完整统计表](replay_integration_20261208/results/four_system_summary.csv)
- [十二对共识的跨体系结构对应](replay_integration_20261208/results/alignment/MpaD_consensus12_cross_system.csv)
- [12月4日冻结目录](round1_freeze_20261204/README_FINAL.md)
- [已完成RefSeq主批快照](round1_refseq_completed_20261204/README_FINAL.md)

`round1_stage1_01/`保留本地最初的等待历史；它不再代表最新进度。此前UniProt补充批及AndK排除版本也原样保留，见 [默认补充批](supplement_uniprot_20261204/README.md) 和 [AndK审查后补充批](supplement_uniprot_reviewed_20261204/README.md)。不要把8×446的旧补充集、8×445的RefSeq默认集、14×446的证据合并集与480×437的背景集混为一套模型。

融合参考DAA35181.1为853 aa，比较窗口52–501，锚点E364/R367/C449。所有MpaD评分坐标使用融合参考编号；437个模型列另行映射。没有对MpaE或P450–水解酶跨域耦合评分。

下一阶段是以CYP631家族和BGC证据补充独立同源，以及单独检查DCA数值终止。两个文献单域对照见 [CYP631说明](../literature_notes/known_CYP631_controls_20261204/README.md)。
