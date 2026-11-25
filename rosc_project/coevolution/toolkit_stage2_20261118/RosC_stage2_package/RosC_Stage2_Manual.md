家族范围复核  FG loop 诊断  后续执行方案

BEEP  ·  版本 2.0  ·  2026 年 11 月 18 日  ·  Asia/Tokyo

当前应推进第二阶段的家族与对齐复核。第一阶段已经完成 homolog、双参考筛查、MSA 和 Neff，但现有序列集仍是暂定 RosC preferred P450 集合，尚不能作为已验证的 RosC 同功能家族。

| 层级 | 本次确认的状态 |
| --- | --- |
| 第一阶段冻结结果 | 250 条序列 × 382 位点；Neff 136.117385；Neff/L 0.356328 |
| 本次新增实测 | 独立权重复算、FG loop 诊断、5 个结构 12 条链映射、两棵探索性树比较 |
| 本次新增材料 | 249 条候选复核表；16 条候选优先队列；可复运行脚本与 WSL 后续入口 |
| 尚未完成 | 独立重比对、含 RosD 的正式树、候选 BGC 验证、MIp/DCA |
| 当前决定 | 继续进行第二阶段；生物学解释保持 HOLD |

### 最重要的发现

L176 的原始占有率为 151/250 = 60.4%；冻结权重下占有率为 54.13%。它仍不在 382 位点模型中，不能写成“得分低”或“不重要”。

9VGN 是 P107S/L176Q 双突变体，其 A、B、C 链均无 176 位点 CA 坐标；野生型 9VGM 及三个配体复合物均能观察该位点。

去除参考 160–195 区间后，两棵树共享 219/247 个非平凡分裂。该敏感性检查不能替代 RosD 对照与 BGC 证据。

使用顺序：先读第 2–5 页的实测结果，再按第 6–9 页执行后续工作。第 9–10 页规定进入 MIp/DCA 的条件。TxtC 冻结结果不属于本轮工作范围。

## 1 冻结基线与复算结果

审查基于 GitHub byep101/BEEP 的 main 快照 467e9b9fa398e6b82450bdfa5b5e10615c280fb0，仓库最近提交日期为 2026 年 11 月 16 日。本次使用固定提交读取的原始字节，未改写第一阶段文件。[R1]

| 项目 | 冻结记录 | 本次复核 |
| --- | --- | --- |
| 输入集合 | 249 条候选 + RosC 参考 | 250 个唯一 ID；最终序列无完全重复 |
| 完整 MSA | 250 × 697 | 参考非 gap 投影完整恢复 405 aa |
| 最终 focus | 250 × 382 | 与 column_map 的投影逐序列一致 |
| 4 个权威文件 SHA256 | manifest 中的哈希 | 4/4 匹配 |
| Neff | 136.1173853923854 | 独立复算一致 |
| 权重最大绝对差 | — | 3.33 × 10⁻¹⁶，仅浮点表示差异 |

### 保持原有权重定义

两条序列在最终模型中共同观察到的标准氨基酸位点须达到 0.7L；在这些共同有效位点上的 identity 须达到 0.8，才互为邻居。每条序列包含自身，权重为 1/邻居数；Neff 为权重总和。这里的 identity 分母不是所有 L 列，也不把 gap-gap 当成相同残基。

本次用独立 NumPy 实现和整数阈值比较复算，没有直接调用旧工具包的 Neff 函数。5 项合成检查覆盖阈值、自身计数、权重、Newick 分裂和输入序列保护；均通过。

### 达标的范围

Neff/L ≥ 0.30 仅是本项目的技术规划目标，不证明 DCA 的可靠性，也不证明家族纯度。RosC 相对 RosD 的 bitscore 优势只排查了一个比较方向；仍可能混有其他 P450 功能群。E283/R286/C354 已用于入选过滤，因此其完全保守不能再作为独立的家族验证证据。

证据文件：results/tables/input_hash_check.tsv、results/summary.json，以及原阶段的 05_qc/independent_validation.json。

## 2 FG loop 的当前限制

在同一份完整 MSA 的 RosC 参考坐标上检查 160–195 区间。原始占有率使用 250 条序列；加权占有率使用已冻结的 382 位点模型权重。两者均属于描述性诊断，不用于改写 70% 的入模阈值。

| 参考位点 | 有残基条数 | 原始占有率 | 加权占有率 |
| --- | --- | --- | --- |
| 174 | 196 | 78.4% | 85.62% |
| 175 | 154 | 61.6% | 57.00% |
| 176 | 151 | 60.4% | 54.13% |
| 177 | 117 | 46.8% | 35.46% |
| 178 | 154 | 61.6% | 55.49% |
| 179 | 156 | 62.4% | 56.59% |
| 180 | 158 | 63.2% | 58.06% |
| 181 | 245 | 98.0% | 96.33% |

图 1  160–195 区间占有率。虚线阈值为冻结方法规定的 70%。

![图 1  160–195 区间占有率。虚线阈值为冻结方法规定的 70%。](results/figures/FG_loop_occupancy.png)

L176 列中有 34 条为 Leu、99 条为 gap，其余为其他氨基酸。当前只能说“在该比对列缺失或被对齐为 gap”，不能判断 99 条都发生了真实生物学缺失。175–180 连续低占有率提示应检查局部插缺与比对稳定性。

下一步保持同一批 250 条原始序列，使用 L-INS-i 重比对，并比较每条序列在参考位点上对应的未比对序列索引。不能仅比较字母是否相同；重复氨基酸可能掩盖错位。

## 3 结构编号与缺失坐标

已解析仓库冻结的 9VGM、9VGN、9VGQ、9VGP、9VGO，共 12 条蛋白链。PDB DBREF 与 mmCIF struct_ref_seq 指定天然 RosC 映射为作者编号 22–405；18–21 是表达标签，不能按相同数字强行映射到天然序列。

| 结构与用途 | 链 | 天然位置 CA 数 | 176 位点 |
| --- | --- | --- | --- |
| 9VGM  野生型 apo | A / B / C | 384 / 384 / 384 | 全部观察到 L |
| 9VGN  P107S/L176Q | A / B / C | 379 / 379 / 381 | 三条链均无坐标 |
| 9VGQ  RS-B 复合物 | A / B | 384 / 384 | 均观察到 L |
| 9VGP  RS-A 复合物 | A / B | 384 / 384 | 均观察到 L |
| 9VGO  RS 复合物 | A / B | 384 / 384 | 均观察到 L |

天然映射区间内，9VGN 中可见的差异为 P107S，其余可观察位置无意外氨基酸差异。L176Q 是构建体注释中的突变，但由于该位置无坐标，不能从 ATOM 记录读取出 Gln。此结果与原始研究对突变体 FG loop 无序区的描述相符。[R3]

| 参考位点 | 最终模型列 | 结构解释 |
| --- | --- | --- |
| P107 | 94 | 野生型为 P；9VGN 中为 S |
| L176 | 不在模型中 | 多数结构可见；9VGN 缺坐标 |
| S248 / S254 | 228 / 234 | 映射保留，避免与模型列号混用 |
| V277 / I319 | 257 / 299 | 映射保留 |
| E283 / R286 / C354 | 263 / 266 / 334 | 过滤锚点，不作为独立验证 |

### 两种缺失必须分开记录

MSA gap 是序列比对中的状态；晶体缺失坐标是结构模型的可观察性限制。二者既不等价，也不能相互证明。跨结构直接比较绝对 B factor 还会受到分辨率、晶体环境和精修影响，本轮未据此进行动力学因果推断。

后续结构显示优先使用作者残基编号 auth_seq_id，并保留链 ID。成果表：structure_chain_QC.tsv 与 structure_benchmark_map.tsv。

## 4 探索性树与复核队列

在不改变第一阶段模型的前提下，使用 FastTree 2.2.0 构建两棵探索性树：主树采用全部 382 列；敏感性树移除参考 160–195 区间内已保留的 29 列，剩余 353 列。两者均有 250 个叶节点，均未加入 RosD。[R4]

| 比较项目 | 实测结果 |
| --- | --- |
| 方法 | LG + CAT20 搜索，Gamma20 枝长重估；随机种子 20261118 |
| 支持度 | SH-like 局部支持度；不是 UFBoot 或传统 bootstrap |
| 每棵树非平凡分裂 | 247 |
| 共同分裂 | 219；占各树的 88.66% |
| 未加权 RF 距离 | 56；标准化 RF = 0.11336 |
| 可支持的判断 | 该列区间的移除会改变部分拓扑；需要后续独立方法复核 |
| 不可支持的判断 | RosC 功能家族已经确认；已完成 RosC/RosD 分离 |

当前比较是去除区间的敏感性实验，不是两种 MSA 算法的比较，也不是生物学重复实验。共有分裂很多不等于关键分群已经可靠；尚未判断改变的分裂与功能类别是否相关。

### 候选审查顺序

已生成全部 249 条候选的空白 BGC 证据表，并给出 16 条候选的优先队列，另附 RosC 参考行。队列兼顾距离参考较近的序列、L176 的 gap/非 gap 示例，以及最大化已有采样覆盖的序列差异。它不是“保留名单”，未删除任何候选。

| 优先示例 | 原因 |
| --- | --- |
| WP_132399640.1 | 参考邻近候选；Micromonospora sp. KC207 |
| WP_271685481.1 | 参考邻近候选；Streptomyces sp. ACA25 |
| WP_228772061.1 | 参考较近、L176 为 gap 的示例 |
| 其余见 BGC_review_queue.tsv | 逐条保留选择原因和待填证据字段 |

仅完成这 16 条审查不能认证其余 233 条。任何最终 curated 集合都需要逐条来源，或有可审计的分群证据和明确的不确定记录处理。

## 5 复现本次结果

解压 RosC_Stage2_Research_Package_20261118.zip。以下命令在 WSL Bash 中执行；将首行路径换成实际解压目录。所有脚本遇到已存在的输出目录都会停止，防止覆盖旧结果。

```bash
cd /path/to/RosC_stage2_package
python3 -m unittest test_stage2.py -v
gcc -O3 -o tools/FastTree tools/FastTree.c -lm
python3 analyze_stage2.py --source-root source \
  --out results_reproduced --fasttree tools/FastTree
```

依赖：Python 3.10 或以上、NumPy、pandas、Matplotlib，以及用于编译 FastTree 的 gcc。脚本不要求 BLAST、MAFFT 或 plmc。使用已有科研环境即可；本包不自动安装依赖。

| 验收项目 | 应看到的结果 |
| --- | --- |
| 单元检查 | 5 项全部通过 |
| 权威输入哈希 | 4/4 匹配 |
| Neff | 136.1173853923854；允许浮点舍入误差 |
| L176 | 151 条有残基，99 条 gap；加权占有率约 0.541328 |
| 结构链数 | 12；天然映射区间无意外差异 |
| 树叶节点 | 两个文件均为 250 条，ID 与冻结模型一致 |

本轮编译的 FastTree 二进制 SHA256、输入文件 SHA256 和实际树命令均记录在 results/run_manifest.json 与 summary.json。源代码从作者仓库读取，Git blob 为 2db352be51a7b659f3289942a1dc4999a4649337。不同编译环境可能产生微小数值差异，应记录版本与日志，不以二进制哈希不同判定数据错误。

### 包内目录

| 目录或文件 | 用途 |
| --- | --- |
| source/ | 固定提交的相关输入与历史记录 |
| results/ | 本次已执行的诊断、图、树、表和日志 |
| analyze_stage2.py | 本次诊断的复现入口 |
| alignment_review.py | 两种 MSA 的逐序列对应检查 |
| run_followup_wsl.sh | 下一轮 L-INS-i 和 IQ-TREE 执行入口 |
| prepare_followup.py | 准备同一批序列和独立的树输入 |

## 6 下一步重比对与正式建树

本页操作已写入脚本，但本次未实际运行：当前计算环境没有 MAFFT 和 IQ-TREE。已有的两棵 FastTree 树不能代替这里的分析。后续使用你原有 WSL 环境，并先确认依赖。

```bash
cd /path/to/RosC_stage2_package
command -v mafft
command -v iqtree2
mafft --version
iqtree2 -version
bash run_followup_wsl.sh followup_alignment_phylogeny_v1
```

若 iqtree2 命令不存在，先检查本机是否安装为 iqtree 或 iqtree3；核对版本帮助后调整脚本，不直接在未知版本上替换参数。脚本采用 IQ-TREE 2 常用选项。[R6]

| 步骤 | 脚本中的行为 | 验收 |
| --- | --- | --- |
| 1 同批输入 | 从旧完整 MSA 去 gap，恢复同一批 250 条 | ID 与未比对序列完全相同 |
| 2 对齐敏感性 | MAFFT --localpair --maxiterate 1000；4 线程 | 输出非空，日志正常，参考保持 405 aa |
| 3 对应比较 | 对比每条序列的未比对残基索引 | 查看 160–195，重点 175–180 |
| 4 RosD 对照 | 250 条加 RosD，独立重比对 251 条 | RosD 只进入树，不进入主共进化集合 |
| 5 树专用列集 | RosC 非 gap 投影，70% 占有率过滤 | 另存 mask；不替换主模型 |
| 6 正式树 | MFP；UFBoot 1000；SH-aLRT 1000；固定种子 | 保存 iqtree/log/treefile/contree |

### 阅读对齐稳定性结果

alignment_site_stability.tsv 给出各参考列在两种比对中的占有率，以及两边都有残基时是否仍对应同一未比对残基。FG_loop_sequence_correspondence.tsv 区分同一残基、双侧 gap 和映射改变。

不要为了让 L176 入模而降低旧阈值；也不要只留下该列非 gap 的序列后宣称问题解决。若两种对齐对该区域仍有明显分歧，保留两个版本，结合结构和可信分群人工检查。

## 7 BGC 与功能分群审查

从 BGC_review_queue.tsv 开始试审，再补齐 BGC_review_all_candidates.tsv。每条候选必须保留 accession、assembly、核酸 accession、CDS 坐标、链方向、证据链接和审查日期。

| 顺序 | 具体操作 | 必须记录的限制 |
| --- | --- | --- |
| 1 蛋白到基因组 | NCBI Protein → Identical proteins / Genomic records → 选择真实编码位置 | WP_ 蛋白可能对应多个基因组，不存在天然唯一邻域 |
| 2 核对蛋白 | 确认所选 CDS 翻译与候选蛋白一致，保留版本号 | 不能只按物种名或类似注释匹配 |
| 3 保存邻域 | 保存带 CDS 注释的 GenBank；先看上下游约 20 kb，必要时扩展到完整区域 | 20 kb 是查看窗口，不是 BGC 边界；contig 末端应标记 |
| 4 多证据判断 | 检查 PKS、RosD-like P450、其他相关基因和基因排列，并与参考区段比较 | 单个 P450 或单个 PKS 注释不足以证明 RosC 功能 |
| 5 交叉复核 | 结合含 RosD/已知功能对照的树、序列相似性和邻域证据 | 树的高支持度不等于同功能 |
| 6 分类归档 | supported / alternative_P450 / uncertain，并写明理由 | 未知保持 uncertain；不按属名、L176 字母或期望结果筛选 |

NCBI 的 WP_ 记录代表非冗余蛋白序列，可关联多个核酸记录。一个 accession 的一个邻域证据不能自动外推到所有实例；建议使用 accession + assembly + CDS location 作为证据主键。[R7]

### 已完成的参考邻域核对

AB740326.1 是 9,036 nt 区段，本次解析到 7 个 CDS。rosC 为 complement(4633..5850)，rosD 为 6473..7684，rosAI 为 7765..>9036，后者为不完整片段。该参考区段不能当作完整 rosamicin BGC。

MIBiG BGC0002086.3 / CP058322.1 的来源为 M. carbonacea，当前 RosC 参考为 M. rosaria / AB740326.1。两者应单独记录，只有在直接序列和上下文对应支持时才建立交叉引用。

## 8 人工复核与进入模型的条件

| 证据门槛 | 通过应具备什么 | 未通过如何处理 |
| --- | --- | --- |
| 来源完整 | 每条输入可追溯到原始序列、版本、哈希 | 隔离来源不明或序列不一致的条目 |
| 功能范围 | 同源关系、对照树及邻域有相互支持的证据 | 保留暂定集合；不称为 RosC orthologs |
| 对齐稳定性 | 关键区段的残基对应可解释；不同方法的分歧被记录 | 保留不确定区段；不强行恢复 L176 |
| 多样性 | 新 curated 集合重新计算 N、L、Neff 和权重 | 深度下降时先报告，不放宽标准凑数 |
| 偏差检查 | 明确去重、覆盖率、锚点和家族筛查造成的偏差 | 分开报告原始集合与分析集合 |
| 可复现性 | 输入、参数、软件、脚本、日志及人工决定均归档 | 不将缺失日志的结果标为最终版本 |

建议让近藤老师确认家族定义和边界案例后再冻结 curated 集合。人工表应记录审查人及证据，而不是把一个“同意”字段视作生物学证明。RosC/RosD 是两个比较参考，不是覆盖全部其他 P450 功能的完备对照集。

### 下一次 run 的约定

保留 round1_homolog_neff_20261116 原样；第二阶段结果单独保存。新的输入集合或方法变化使用新的 run ID。

把每条被排除的序列及理由写入 exclusion_audit.tsv；不能只提供最后 FASTA。

column_map 至少包含原始 MSA 列、RosC 参考位置、最终模型列、参考残基、gap/占有率和保留原因。

最终模型的精确去重和权重计算必须在最终列集上完成；筛选或改列后不能复用旧权重。

如果 L176 最终仍被剔除，将其标记为“本模型无法评估”，结构与文献证据仍可单独报告。

本轮的状态仍是：第二阶段诊断已完成，完整家族验证未完成，MIp/DCA 尚未运行。

## 9 后续 MIp 与 DCA 的研究设计

以下是通过上一页门槛之后的分析约定，不表示本次已经执行。先冻结一份可信集合与列映射，再使用一致的序列权重运行两种方法。不要直接套用 TxtC 或 TamI 的 Neff、坐标和输出。

| 环节 | 需要事先固定并报告 |
| --- | --- |
| MIp | gap 是否为第 21 状态、频率权重、伪计数策略、对角线及 APC 的实现 |
| DCA | 具体 plmc 版本、外部权重读入情况、字母表、正则化、停止条件及 CN 分数定义 |
| 位点对完整性 | L(L−1)/2 个唯一坐标对、有限分数、参考编号映射无丢失 |
| 候选集合 | 按 RosC 参考位置间距定义非局部对；区分恒定位点和可变位点 |
| 稳健性 | 固定输入的优化检查、合理参数扰动、分群或去冗余敏感性 |
| 结构比较 | 只使用可观察残基对；报告分母、距离定义和背景集合 |
| 统计解释 | 描述性相关与显著性检验分开；考虑序列非独立和多重比较 |

例如当前 382 位点若进入全对计算，理论位点对数为 72,771；这只是文件完整性预期，不代表本轮已有这些分数。实际 curated 模型若改变 L，应重新计算。

MAXIMUMITERATION、ROUNDING_ERROR、MINIMUMSTEP 等停止状态不能自动记为收敛；退出码为 0 或已有分数文件也不能替代优化验收。MIp/DCA 的 top-list 重叠并非功能验证，空间接近也不直接证明催化因果关系。

### 向导师汇报的简短日语

RosC の第一段階では、250 配列・382 位置の暫定モデルを得て、Neff/L は 0.356 でした。今回、重みの再計算、FG loop の欠損状況、5 構造の残基対応、および探索的系統樹の感度を確認しました。Leu176 は占有率不足で現行モデルに含まれません。次は、同じ配列群の再アラインメント、RosD を含む系統解析、BGC 近傍の確認を行い、解析対象群を確定した後に MIp/DCA へ進みたいと考えています。

## 10 文件清单与证据来源

| 文件 | 阅读用途 |
| --- | --- |
| results/summary.json | 所有本次实测摘要和未完成事项 |
| results/tables/FG_loop_160_195.tsv | 局部占有率、gap、残基计数与参考映射 |
| results/tables/structure_benchmark_map.tsv | 5 结构 × 各链的已知研究位点对应 |
| results/trees/*.nwk 与日志 | 已运行的两棵探索性树；不含 RosD |
| results/tables/BGC_review_queue.tsv | 16 条候选的优先审查顺序，外加参考 |
| results/tables/BGC_review_all_candidates.tsv | 249 条候选的全量待填证据表 |
| results/tables/reference_locus_features.tsv | 参考 9 kb 区段的 7 个 CDS |
| PACKAGE_SHA256SUMS.tsv | 交付包的完整文件校验清单 |

R1  仓库固定快照与阶段一 README：

https://github.com/byep101/BEEP/tree/467e9b9fa398e6b82450bdfa5b5e10615c280fb0/rosc_project/coevolution/round1_homolog_neff_20261116

R2  本次复算与结构证据：包内 results/；结构原始文件来自同一提交的 rosc_project/data/raw/pdb/。参考序列与邻域来自 AB740326.1。

R3  Iizaka 等 2025，Enzyme engineering of cytochrome P450 RosC provides mechanistic insights into factors controlling iterative oxidation。DOI 10.1007/s00253-025-13648-2；PMID 41366128。结构用途与缺失区域采用原研究说明，并与本地坐标核对。

R4  FastTree 作者文档：https://morgannprice.github.io/fasttree/；Price 等 2010，DOI 10.1371/journal.pone.0009490。

R5  MAFFT 作者文档：https://mafft.cbrc.jp/alignment/software/algorithms/algorithms.html

R6  IQ-TREE 官方教程：https://www.iqtree.org/doc/Tutorial；命令参考：https://iqtree.github.io/doc/Command-Reference

R7  NCBI RefSeq 非冗余蛋白与 IPG 说明：https://www.ncbi.nlm.nih.gov/refseq/about/nonredundantproteins/；https://www.ncbi.nlm.nih.gov/ipg/docs/faq/

在线文档核对日期：2026 年 11 月 18 日。数值结果采用仓库冻结字节及本次计算；文献解释、当前记录和未执行计划分别标记。
