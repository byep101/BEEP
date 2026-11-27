# RosC 第一轮探索性共进化结果

2026-11-27（Asia/Tokyo）。**已完成稳定核心 MIp/APC、plmc DCA、同集合比较和野生型结构基础映射，并经独立核验冻结。** 范围为 RosC 参照检索得到的现有近缘 P450 候选池，包含 TylI 相似成员；RosC 特异功能结论仍为 HOLD。

| 输入与优化器 | 实测结果 |
| --- | --- |
| 原诊断投影 → 最终模型 | 250 × 396 → 250 × 313 |
| 不稳定参考位置 / 移除的已有模型列 | 92 / 83 |
| 投影重复 / 行列覆盖新增移除 | 0 / 0 |
| Neff / Neff每列 | 118.608896 / 0.378942 |
| 每方法完整位点对 / 共同比较对 | 48,828 / 42,938 |
| DCA参数 | 外部权重；lambda_h=0.01；lambda_e=65.73；4线程；-f、-g；上限100次 |
| 实际优化器状态 | ROUNDING_ERROR，第77次停止；退出码0，未确认收敛 |
| Top20 / 50 / 100 方法交集 | 7 / 16 / 32 对 |
| 同集合 Spearman相关 | 0.732965 |
| 9VGM A链 Top20 接触 | MIp 7/20；DCA 15/20；双方均20/20可评价 |
| 9VGM A链 Top50 接触 | MIp 11/50；DCA 22/50；双方均50/50可评价 |

权重要求共同非gap覆盖≥0.7L，且共同覆盖内相同率≥0.8，包含自身。MIp 采用21状态经验频率、无伪计数、自然对数及全非对角APC。DCA 的 CN 已由 plmc 做APC，不再重复校正；-g 下势函数使用20个氨基酸状态。比较要求双方使用相同可变位点对及参考间隔≥6；gap不作为判断氨基酸可变性的替代。结构按≤5 Å最小重原子距离记接触，分母为可评价对。

9VGM 的实体1、链A中，实体位置5–388与RosC参考22–405的384个残基完全一致，且全部具有坐标。参考1–21未包含在构建体中；实体额外前缀GSHM不强行对应。完整编号、插入码与坐标状态见 [结构映射](results/structure/9VGM_A_reference_mapping.csv)。

| 检查位点 | 模型状态 | MIp最佳pair名次（伙伴） | DCA最佳pair名次（伙伴） |
| --- | --- | --- | --- |
| P107 | 保留、可变 | 978（191） | 118（151） |
| L176 | excluded_alignment_uncertainty | NA | NA |
| S248 | 保留、可变 | 337（298） | 302（163） |
| S254 | 保留、可变 | 467（243） | 32（281） |
| V277 | 保留、可变 | 30（369） | 4（369） |
| E283 | 保留、不变 | NA | NA |
| R286 | 保留、不变 | NA | NA |
| I319 | 保留、可变 | 297（309） | 163（405） |
| C354 | 保留、不变 | NA | NA |

九个位点均有可靠结构坐标。不变位点无合格共变排名，不能据此判断为不重要。V277–369 是后续可核查的高分联系，当前不作因果或突变优先级结论。L176的屏蔽依据见 [原对齐敏感性表](input/source/site_mapping_sensitivity.tsv)。

三张图：[Top20对照](results/figures/figure1_top20_comparison.png)、[同集合分数关系](results/figures/figure2_score_relationship.png)、[结构接触](results/figures/figure3_structure_contacts.png)；同时保存SVG。完整表格见 [九位点状态表](results/compare/fixed_site_review.csv)、[输入与优化器表](results/input_optimizer_summary.csv)、[全排名](results/compare/ranked_comparison.csv)。

核验入口：[validation.json](validation.json)、[run_manifest.json](run_manifest.json)、[冻结清单](frozen_sha256.tsv)。只读复核命令：从本目录运行 `python3 scripts/validate_rosc_round1.py`。4项预处理边界测试通过；最终核验独立复算权重、完整pair集合、有限值、参考字母、二进制模型、排名和全部Top50结构距离。状态为 `FROZEN_EXPLORATORY` / `COMPLETE_VALIDATED`，同时保留 `optimizer_converged=false` 与 `optimization_review_required=true`。

局限：稳定仅表示已测试对齐之间对应一致；候选池的功能范围未确认；优化器未确认收敛；接触分析限于单一结构链。200次补跑未触发（非MAXIMUMITERATION），正则化敏感性未运行。后续工作见 [第二轮清单](review/deferred_tasks.md)。本轮不修改已完成的第一、二阶段输入和结果。

156,302,305字节的 `results/dca/plmc.params` 仅保存在本机，已列入哈希清单并由Git忽略；未上传远端。脚本及源文件哈希、真实命令、返回码与软件版本均在manifest。plmc参数与CN含义依据[官方说明](https://github.com/debbiemarkslab/plmc)，二进制字段核对见 [格式说明](review/parameter_format_note.md)。
