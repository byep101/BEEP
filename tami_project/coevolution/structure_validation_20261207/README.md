# TamI 共进化结构验证与 DCA 复核

日期：2026-12-07。基于第二轮冻结的 457 条序列、401 个模型位点（Neff=190.197493，Neff/L=0.474308），完成了手册复现、完整合格配对的双结构映射、接触富集对照和 DCA 数值诊断。本轮支持高分配对具有结构接触富集；DCA 优化仍未确认收敛，候选也尚未获得 TamI 功能特异性的证明。

## 主要结果

手册中的 10 个共识对、9 个接触，以及 L101/L244/L295 的距离和单残基排名全部复现。扩展到各方法自己的 Top50 后，6XA2 A 链上的接触比例为 MIp 14/47、DCA 31/50，不能把交集的 9/10 当作全部预测的准确率。分母只包含两个端点都有坐标的配对。

| 结构 | 配对集合 | 原定对数 | 可评估对数 | ≤5 Å 接触 | 可评估集合接触率 |
| --- | --- | ---: | ---: | ---: | ---: |
| 6XA2 A | MIp Top20 | 20 | 18 | 7 | 38.9% |
| 6XA2 A | MIp Top50 | 50 | 47 | 14 | 29.8% |
| 6XA2 A | DCA Top20 | 20 | 20 | 14 | 70.0% |
| 6XA2 A | DCA Top50 | 50 | 50 | 31 | 62.0% |
| 6XA2 A | 两方法 Top50 交集 | 10 | 10 | 9 | 90.0% |
| 6XA3 A | MIp Top20 | 20 | 9 | 6 | 66.7% |
| 6XA3 A | MIp Top50 | 50 | 22 | 10 | 45.5% |
| 6XA3 A | DCA Top20 | 20 | 19 | 12 | 63.2% |
| 6XA3 A | DCA Top50 | 50 | 48 | 25 | 52.1% |
| 6XA3 A | 两方法 Top50 交集 | 10 | 10 | 7 | 70.0% |

6XA3 缺失参考 75–91 区段的坐标，该区段包含许多 MIp 高分端点，因此两结构的 MIp 可评估分母差别很大。只比较两结构都可评估的固定配对时，MIp Top50 的接触数为 13/20→10/20，DCA 为 30/48→25/48。详见 [共同可评估集合](results/structure/paired_evaluable_contact_summary.csv)。缺坐标不计作非接触。

![各方法高分配对的结构接触曲线](results/figures/contact_precision_curves.png)

图中曲线对应冻结排名，接触定义为已建模重原子的最近距离 ≤5 Å；横轴保留原始 Top K，分母按各结构的可评估配对计算。叉号为精确匹配序列间隔的随机期望。

## 共识配对在两种构象中的表现

| 残基对 | 冻结 MIp 名次 | 冻结 DCA 名次 | 6XA2 距离 Å | 6XA3 距离 Å | 复核判断 |
| --- | ---: | ---: | ---: | ---: | --- |
| R35–P49 | 2 | 5 | 3.80 | 3.50 | 两构象均接触 |
| F16–Y24 | 7 | 2 | 3.39 | 3.32 | 两构象均接触 |
| R278–D378 | 8 | 1 | 2.63 | 3.00 | 两构象均接触，远离底物 |
| H297–L321 | 12 | 43 | 3.52 | 3.61 | 两构象均接触，H297 靠近底物 |
| T299–L399 | 15 | 30 | 4.82 | 4.17 | 两构象均接触，两个端点均靠近底物 |
| L281–G374 | 18 | 3 | 3.50 | 4.12 | 两构象均接触 |
| F156–K178 | 34 | 47 | 4.01 | 7.08 | 接触依赖构象与距离阈值 |
| D152–K178 | 38 | 37 | 3.29 | 12.17 | 结合态接触，非结合态不接触 |
| P20–P170 | 42 | 36 | 33.40 | 38.84 | 两构象均为链内远距离配对 |
| G136–V375 | 50 | 23 | 4.75 | 4.59 | 两构象均接触 |

原始原子名和未舍入距离保存在 [共识表](results/structure/consensus_top50_both_structures.csv)。5 Å 判定使用未舍入距离。阈值改为 4/5/8 Å 时，共识接触数在 6XA2 为 6/9/9，在 6XA3 为 4/7/8，不能将阈值选择与构象变化混为同一影响。

P20–P170 在 6XA2 A–H 八条链内均相距约 32.80–33.42 Å，在 6XA3 A 链为 38.84 Å。该检查不包括晶体对称邻居，也不解释其共进化分数的生物学成因；目前证据只支持它在这些链内构象中不接触。见 [逐链复核](results/structure/P20_P170_chain_review.csv)。

![共识对的构象比较](results/figures/consensus_conformation_comparison.png)

## 结构随机对照

随机池为同一套合格、且在指定结构中可评估的配对；对每一组 Top K，逐一匹配参考序号间隔 |i−j|，每层无放回抽样。使用超几何分布直接模拟接触计数，10,000 次，随机种子 20261207。全部合格配对中，6XA2 的接触基线为 775/71,326（1.09%），6XA3 为 683/69,443（0.98%）；Top50 含有更多短间隔配对，所以正式对照采用匹配后的基线。

| 6XA2 A 集合 | 实际接触率 | 间隔匹配随机平均接触率 | 相对富集 |
| --- | ---: | ---: | ---: |
| MIp Top50 | 29.8% | 2.32% | 12.9 倍 |
| DCA Top50 | 62.0% | 2.48% | 25.0 倍 |
| Top50 交集 | 90.0% | 2.60% | 34.7 倍 |

这些量描述此候选池内的结构富集。它们不校正系统发育、端点度数、残基组成或结构区域分布，也不是保留系统发育关系的 MSA 零模型。表中随机区间是对照抽样分布，不是实验准确率的置信区间。各选择集合的 Monte Carlo 单侧尾部计数均为零，采用加一修正后的估计为 1/10001；不能据此声称真实 p 值为零。完整数据见 [接触与对照汇总](results/structure/contact_summary_matched_null.csv) 和 [分层定义](results/structure/null_strata.csv)。

## DCA 优化及正则化诊断

沿用原 plmc 二进制（SHA-256 与冻结记录一致）、相同 457×401 比对、相同 external weights、gap-ignore、lambda_h=0.01 和 4 线程。将迭代上限设为 200，分别使用 lambda_J=76、38、152。每次从程序默认初值重新开始，不是从旧参数续跑；本轮只导出 coupling scores。诊断结果独立保留，未替换冻结分数。

| 诊断 | 完成迭代 | 终止状态 | 与冻结 DCA 的 Spearman ρ | Top50 重合 |
| --- | ---: | --- | ---: | ---: |
| 原正则化，cap 200 | 92 | ROUNDING_ERROR | 0.999605 | 49/50 |
| 正则化 0.5 倍，cap 200 | 79 | ROUNDING_ERROR | 0.988577 | 45/50 |
| 正则化 2 倍，cap 200 | 17 | ROUNDING_ERROR | 0.944642 | 41/50 |

冻结结果在第 78 次迭代以 MINIMUMSTEP 终止。本轮原正则化重跑在第 92 次以 ROUNDING_ERROR 终止；这是同超参数重跑的观察，不足以把变化归因于迭代上限。原程序采用 OpenMP，数值归约等运行差异的具体影响未单独隔离。

原始源码显示收敛阈值 epsilon=1e−3，日志的 cond 为梯度范数/参数范数；三个诊断终值分别为 0.54、0.20、1.49，均未满足该条件。MINIMUMSTEP 指线搜索步长小于允许下限，ROUNDING_ERROR 为舍入/线搜索条件失败，均不能按正常收敛处理。[plmc 原始优化器接口](https://github.com/debbiemarkslab/plmc/blob/master/src/include/lbfgs.h) 给出了这些状态的定义；本地使用的源文件快照和哈希保存在 `results/dca_review/`。

因此，增加 cap 并未解决数值终止。正则化敏感性同时混入了不同优化终点的影响，尤其 2 倍正则化只运行了 17 次；不能把排名变化完全归因于正则化。下一步应独立检查计算精度、线搜索与梯度一致性，再用通过收敛检查的模型比较正则化。原二进制、原参数和原始冻结结果均保留。

## 已知 Leu 与优先复核候选

| 位点 | 模型列 | MIp 单残基名次 | DCA 单残基名次 | 到底物 Å |
| --- | ---: | ---: | ---: | ---: |
| L101 | 91 | 253 | 363 | 3.47 |
| L244 | 234 | 238 | 157 | 4.20 |
| L295 | 285 | 105 | 73 | 3.63 |

单残基名次按该残基所有合格配对的最高分排序，并列采用相同竞赛名次。三个位点均可评分，均未进入单残基 Top20，也均未出现在十对共识中。但是，**DCA 自身 Top50 已包含 L295–I400（第 42 对）**：6XA2/6XA3 距离分别为 3.74/4.21 Å，三个诊断 DCA 名次分别为 39/41/38。其 MIp 配对名次为 2604，因而不在交集中。“未进入共识”“未进入单残基 Top20”和“未被任一高分配对回收”是不同结论。

优先保留以下配对供功能范围和 BGC 证据复核，不赋予未经验证的综合功能分数：

| 配对 | 本轮支持 | 后续解释重点 |
| --- | --- | --- |
| H297–L321 | 共识；两构象均接触；H297 距底物 4.15 Å；三个诊断均在 DCA Top50 | 区分一般 P450 结构约束与 TamI 底物选择性 |
| T299–L399 | 共识；两构象均接触；T299/L399 距底物 3.38/3.08 Å；三个诊断均在 DCA Top50 | 核对邻近口袋配对的同源功能背景 |
| L295–I400 | 已知位点相关；DCA 单方法回收；两构象接触；三个诊断均在 DCA Top50 | 结合已知 L295 生化证据，检验 I400 的独立证据 |
| F156–K178、D152–K178 | 结合态接触，非结合态远离；部分正则化诊断跌出 Top50 | 检验构象及优化敏感性，不直接解释为变构机制 |
| P20–P170 | 两种方法共同高分，但所有已检查链内构象均远离 | 留作假阳性/谱系相关性等可能成因的诊断对象 |

底物 5 Å 内共有 23 个已观察残基，其中 V42/P43/V44/C45 在模型中因低占有率被过滤，排名保持 NA。这四个位点不能视作共进化阴性。全长 413 位点的模型状态、熵、单残基排名、最佳伙伴、底物/Fe 距离见 [残基注释](results/structure/residue_annotation.csv)；口袋子集见 [口袋复核表](results/structure/pocket_residue_review.csv)。

当前扩展序列集仍主要依据通用 P450 注释、数值 QC 和保守 motif 建立。TamI orthology、BGC 邻域与具体底物功能未系统确认，故这里的结构支持不能转化为 TamI 特异功能认定或突变效果预测。

## 输入、复现及交付文件

结构预先固定为 [6XA2 A 链底物结合态](https://www.rcsb.org/structure/6XA2) 和 [6XA3 A 链非结合态](https://www.rcsb.org/structure/6XA3)。本轮使用仓库已有的 PDB/mmCIF 快照，未替换为网页当前版本。用 CIF 完整 polymer scheme 校验天然区段：6XA2 参考 2–413，6XA3 参考 2–412；表达标签不并入参考序列。已观察天然残基分别为 399 和 392 个。两个结构均无天然区段氨基酸不一致；6XA2 A 链 PDB 与 CIF 原子及坐标也逐一一致。

配对池沿用冻结 MIp 的 `eligible_nonlocal_variable=1`，共 75,137 对，两个位点均可变，参考序号相隔至少 6。DCA 使用同一配对池，CN 不再次做 APC。按分数降序、参考坐标升序打破并列。最近距离使用 model 1、occupancy>0 的非 H/D 原子；同名原子优先高 occupancy，再按 altloc 字典序。两份完整分数表按手册的 CRLF 规范化方式校验冻结 SHA-256，另保存本地实际字节哈希。

在 BEEP 根目录运行。原手册仅需标准库；扩展分析使用现有 WSL 环境中的 NumPy 1.26.4、SciPy 1.15.3、Biopython 1.84、Matplotlib 3.9.2，版本也保存在分析摘要中。

```powershell
python tami_project\coevolution\structure_validation_20261207\reference_package\check_tami.py . tami_project\coevolution\structure_validation_20261207\results\manual_recheck
wsl -d Ubuntu-22.04 -- /home/byep101/venvs/tami_structure/bin/python /mnt/c/Users/31441/Desktop/work/BEEP/tami_project/coevolution/structure_validation_20261207/scripts/analyze_structure.py
wsl -d Ubuntu-22.04 -- /home/byep101/venvs/tami_structure/bin/python /mnt/c/Users/31441/Desktop/work/BEEP/tami_project/coevolution/structure_validation_20261207/scripts/review_dca.py --binary /home/byep101/software/plmc/bin/plmc
wsl -d Ubuntu-22.04 -- /home/byep101/venvs/tami_structure/bin/python /mnt/c/Users/31441/Desktop/work/BEEP/tami_project/coevolution/structure_validation_20261207/scripts/summarize_review.py
python tami_project\coevolution\structure_validation_20261207\scripts\verify_results.py
```

`review_dca.py` 保留已完成的诊断；需要重新推断时应建立另一个运行目录，避免混淆本轮保存的运行证据。

| 文件或目录 | 内容 |
| --- | --- |
| `reference_package/` | 用户手册与配套文件的原样副本，含交互式三维 HTML |
| `results/manual_recheck/` | 从冻结输入重算的手册两份表 |
| `results/structure/all_eligible_pairs_structural.csv` | 全部 75,137 个合格对的排名、双结构距离及最近原子名 |
| `results/structure/MIp_top100_structural.csv`、`DCA_top100_structural.csv` | 便于复核的各方法 Top100 |
| `results/dca_review/frozen_top50_union_candidate_review.csv` | 冻结 Top50 并集 90 对及诊断排名，未重定义候选池 |
| `results/dca_review/rank_stability_summary.csv` | 三次诊断的优化状态和排名重合 |
| `results/dca_review/*cap200/` | 精确命令、stdout/stderr、原始 couplings、完整评分表与摘要 |
| `results/figures/` | 两幅已检查的 PNG 图及可编辑 SVG |
| `input_provenance.csv` | 16 个原有输入的实际字节哈希与 CRLF 规范化哈希 |
| `verification.json` | 独立验证结果 |
| `SHA256SUMS.txt` | 本轮文件的校验清单，清单本身除外 |

独立标准库核验通过：16 个输入的字节哈希未变；对各方法 Top100 并集在两结构中进行 292 次 PDB 独立量距，与 CIF/Scipy 计算的最大差异为 7.11×10⁻¹⁵ Å；全部接触分母、共同可评估配对计数及随机均值的解析期望检查通过。完整冻结分数仍属于探索性结果，后续工作的入口是 DCA 数值稳定性与同源序列的功能/BGC 筛选。
