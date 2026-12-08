# MpaDE / MpaD 第一轮共进化结果

2026-12-04，日本时间。**以 MpaD 为参考的广义真菌 P450 核心区已冻结探索性评分。MpaD 证据合并集在深度检查处冻结为 HOLD。** 两者的参考坐标相同，入组范围不同。跨体系汇总时，应把本批标为 “MpaD reference — broad fungal P450”。

## 同源范围决定能回答的问题

| 数据集 | 最终 N × L | Neff | Neff/L | 本轮交付 |
| --- | ---: | ---: | ---: | --- |
| RefSeq 主批，默认双域 | 8 × 445 | 3.000000 | 0.006742 | MSA、权重、独立复核，HOLD |
| UniProt 双域，排除 AndK（已有补充批） | 8 × 446 | 4.166667 | 0.009342 | 保留已冻结的补充结果，HOLD |
| RefSeq、UniProt 与文献对照的证据合并集 | 14 × 446 | 5.285714 | 0.011851 | MSA、权重、独立复核，HOLD |
| 同一 RefSeq 查询的广义真菌 P450 背景 | 480 × 437 | 191.992903 | 0.439343 | MIp/APC、plmDCA、同集合比较和预测结构接触复核 |

从原 NCBI RID H4B37NZA014 取回全部 500 个返回命中，达本次设定上限。完整蛋白的 accession.version、长度和归一化前后的 HSP 已核对。严格合并集先归并 519 条不同全序列，本地重新检索得到 513 个命中。AndK 依据异途径证据排除。CYP631B4 对照 XP_002339966.1 通过，CYP631C2 对照 XP_001797041.1 的 HSP 与 P450 域覆盖不足；同一基因座的 EAT86510.2 只作别名。最终 14 行含主参考、12 条融合背景序列和 1 条文献支持的单域序列。按 L=446 达到 0.30 需 Neff≥133.8，当前实测仅 5.29。

背景集采用固定的 DAA35181.1 52–501 比较窗口。只在这一比较中，允许缺少 MpaD 特异功能证据的单 P450 域同源；命中质量、HSP 与结构域重叠、E364/R367/C449、行列占有率、去重及权重规则沿用第一阶段。488 条候选通过入组，加入参考后由锚点剔除 7 条、投影去重 2 条，得到 480 行。其中 472 条为单 P450 候选，7 条为融合候选，另有 1 条主参考。比值 0.439343 支持该模型上的探索性比较。

## 广义背景的两种评分

每种方法均覆盖 95,266 个不重复位点对。限于两端均有氨基酸变异、融合参考坐标间隔至少 6 位的共同集合后，剩 88,080 对。该集合上 Spearman ρ = 0.665939。

| 各方法取前 K 对 | 两种方法共有 | MIp 预测结构接触 | DCA 预测结构接触 |
| --- | ---: | ---: | ---: |
| 20 | 5 / 20 | 6 / 20 | 16 / 20 |
| 50 | 12 / 50 | 12 / 50 | 24 / 50 |
| 100 | 29 / 100 | 20 / 100 | 36 / 100 |

MIp 使用同一组外部权重、21 状态、自然对数和全非对角 APC。DCA 复用 RosC 的 plmc 源码版本，采用 -g 和同一组权重，λh=0.01、λe=91.77，上限 100，单精度 OpenMP 四线程。**第 82 次迭代以 MINIMUMSTEP 停止，收敛未获确认。** 冻结的是本次可复核的耦合分数及排序。有限值、位点对覆盖和重复性检查均通过。

结构为 AlphaFold DB 的 AF-I7LRH3-F1 v6，链 A 的 853 个残基与参考逐位相同。437 个模型位置全部可映射；两种方法的 Top100 中所有配对两端 pLDDT 均 ≥70。以最小重原子距离 ≤5 Å 定义接触。作为描述性背景，全部 88,080 个可比对中有 852 个接触。该比较基于预测坐标，不提供实验接触或 MpaD 特异功能证据。[AlphaFold DB](https://alphafold.ebi.ac.uk/entry/I7LRH3)

## 与其他三个体系对照

| 体系及冻结范围 | MSA | Neff/L | 评分状态 |
| --- | ---: | ---: | --- |
| [TamI 第二轮](../../../tami_project/coevolution/round2/TamI_round2_supplemental_search_v1/README_FINAL.md) | 457 × 401 | 0.4743 | 双方法已归档，MINIMUMSTEP |
| [TxtC 广义细菌 P450](../../../txtc_project/coevolution/round1_expanded_20261110/README.md) | 3,860 × 361 | 6.534 | 双方法已归档，MAXIMUMITERATION |
| [RosC 近缘 P450 稳定核心](../../../rosc_project/coevolution/round1_scoring_freeze_20261127/README_FINAL.md) | 250 × 313 | 0.3789 | 双方法已归档，ROUNDING_ERROR |
| MpaD 广义真菌 P450 核心 | 480 × 437 | 0.4393 | 双方法已归档，MINIMUMSTEP |

四套体系可比较各自限定范围内的评分与质量控制。在 MpaD 行保留“广义真菌 P450”范围；MpaD 功能特异位点、天然融合界面以及跨域耦合继续开放。

## 文件入口与复核

- [主批原始检索与完整性检查](../round1_stage1_01/README_FINAL.md)、[两套新增模型的入组规则](cohort_protocol.md)、[合并集别名](reviewed_union/aliases.tsv)、[合并集独立审计](reviewed_union/model_audit.json)。
- [背景最终 MSA](fungal_p450_background/analysis/model.faa)、[外部权重](fungal_p450_background/analysis/weights.tsv)、[列映射](fungal_p450_background/analysis/columns.tsv)。
- [全对 MIp/APC](background_scores/mip_allpairs.csv)、[全对 DCA](background_scores/dca_100/couplings.txt)、[优化日志](background_scores/dca_100/optimizer.log)、[可比对排名](background_scores/comparison/ranked_comparison.csv)。
- [结构编号映射](background_structure/coordinate_map.tsv)、[Top100 距离与置信度](background_structure/top100_contact_validation.tsv)、[结果图](round1_summary.png)、[冻结核验](background_validation.json)、[SHA256 清单](SHA256SUMS)。

在本目录运行 `sha256sum -c SHA256SUMS` 可逐文件校验。由 BEEP 根目录运行以下命令可重做数值复核。评分复现脚本 score_background.py 调用仓库原有 RosC 双方法代码；run_cohort.py 保留两套入组逻辑。工具与参数版本见各模型的 software.json、search.json 和 DCA status.json。

```bash
B=mpade_mpad_project/coevolution
F="$B/round1_freeze_20261204"
python3 "$B/scripts/validate_stage1.py"
python3 "$B/scripts/audit_model.py" "$F/reviewed_union"
python3 "$B/scripts/audit_model.py" "$F/fungal_p450_background"
python3 "$F/validate_structure_scores.py"
```
