# RosC 第二阶段：对齐、系统发育与基因邻域复核

执行日期：2026-11-24—2026-11-25（Asia/Tokyo）。本轮依据用户提供的 2026-11-18 研究计划推进，独立保存结果。第一阶段冻结目录的 67 个文件保持原样；原研究包的 64 项 SHA256 校验通过。

**阶段结论：已经完成独立重比对和全部 249 条候选的基因组定位尝试，发现近缘功能参照 TylI 对现有家族范围构成实质性限制。RosC 同功能家族尚未确认，MIp/DCA 保持未运行。**

正式 IQ-TREE 当前仍在计算；本报告的树章节将以最终输出更新。机器可读状态见 [phylogeny/execution.json](phylogeny/execution.json)，综合核验见 [validation_summary.json](validation/validation_summary.json)。

## 1. 本轮完成了什么

| 工作 | 实测结果 | 解释范围 |
| --- | --- | --- |
| 同一批 250 条序列 L-INS-i 重比对 | 250 × 672；原始完整 MSA 为 250 × 697 | 所有 ID 和去 gap 序列完全保留 |
| 加入 RosD 后重新比对 | 251 × 669；树专用投影 251 × 395 | RosD 为比较参考，未指定为经验证的外群 |
| 对齐诊断投影与重新赋权 | 250 × 396；Neff 138.627958；Neff/L 0.350071 | 不是 curated 模型，不替换冻结的 250 × 382 模型 |
| 候选基因组定位 | 249/249 已尝试；248 个代表实例获得邻域并通过 CDS 翻译核对 | 每条候选一个代表基因组实例，不代表全部实例 |
| 参考邻域标记复核 | 9 条候选达到邻域优先检查规则 | 规则仅用于排序，不证明 rosamicin 功能 |
| 增加 TylI 功能比较参考 | 12 条偏 RosC，87 条偏 TylI，150 条处于 5% 分数边界内 | 原 RosC/RosD 二参考筛查不够界定同功能家族 |
| 补充 TylI 探索树 | 252 × 395，FastTree 完成 | SH-like 局部支持度，不是 bootstrap |
| 来源分离 | 直接核对 MIBiG 与参考 RosC/RosD 序列 | 两个来源相近，但不是同一蛋白或同一基因组 |

最终证据入口为 [249 条候选综合表](integrated_review/candidate_evidence_all249.tsv) 和 [邻域优先候选表](integrated_review/priority_context_candidates.tsv)。表内的 `uncertain` 与 `not_decided` 是保留不确定性，不是遗漏的空值。`frozen_stage1_` 与 `LINSI_diagnostic_` 列分别表示冻结基线与新诊断投影，两个模型的权重不能混用；早期 BGC 工作表继承的 `weight` 列属于冻结基线。

## 2. L176：占有率恢复不等于对应关系可靠

在不增删任何序列、不降低原 70% 阈值的前提下，L176 所在参考列占有率由 **151/250 = 60.4%** 上升至 **250/250 = 100%**。然而，原先有残基的 151 条序列中，仅 **24 条（15.9%）** 仍对应同一个未比对残基索引；全部 250 条中有 **226 条（90.4%）** 对应发生变化，其中 99 条由 gap 变为残基，127 条由原残基改为另一个残基。

这说明该区域对比对方法高度敏感，不能把新列的高占有率直接视为同源位置已经解决。再加入 RosD 时，已有序列中又有 3 条在 L176 改变对应。参考 160–195 区间共 2,491/9,000 个“序列×位点”单元改变对应；405 个参考位置中有 92 个至少出现一次对应变化。其余八个检查位点 P107、S248、S254、V277、E283、R286、I319、C354 的原始残基对应均保持稳定。E283/R286/C354 已用于第一阶段入选过滤，其保守性不能再作为独立的家族验证证据。

![FG loop 对齐敏感性](figures/FG_loop_alignment_sensitivity.png)

新诊断投影中 L176 对应模型列 167，但其生物学解释仍为 HOLD。原冻结模型中 L176 被排除，不能写成“共进化分数低”或“不重要”。结构坐标缺失与 MSA gap 继续分开处理；本轮没有重新解释原手册的 9VGN 缺失坐标，也未用缺坐标推断序列缺失。

可追溯数据：[逐位点变化](evidence_all249/site_mapping_sensitivity.tsv)、[逐序列变化](evidence_all249/sequence_mapping_sensitivity.tsv)、[诊断模型列映射](evidence_all249/LINSI_diagnostic_projection/column_map.tsv)、[重新计算的权重](evidence_all249/LINSI_diagnostic_projection/sequence_weights.tsv)。

## 3. 基因邻域：从 16 条试审扩展到全部 249 条

先完成原优先队列，再对全体候选收集 NCBI IPG、基因组摘要、带 CDS 注释的上下游约 20 kb 区段。代表实例按“精确蛋白 accession 优先、RefSeq 优先、assembly/核酸 accession/坐标字典序”确定；所有映射行另存于 [all_IPG_instances.tsv](bgc_all249/all_IPG_instances.tsv)。IPG 行可能包含同一实例的 RefSeq/INSDC 表示，行数不能当作独立基因组数。

248 条候选的 CDS 注释翻译、从核酸独立翻译的蛋白与冻结候选序列均一致。翻译核对处理了反向链、替代起始密码子、`codon_start` 和部分 CDS 端点。唯一未定位候选是 **WP_152486478.1 / RosC_H000005**：IPG 无可用基因组坐标，保留 GenPept 和明确的失败原因，没有将其判为“没有 BGC”。

至少 **116/248** 个窗口触及 contig 末端；部分 WGS 核酸无法由 ESummary 得到完整 contig 长度，采用直接 EFetch 获取窗口，并标记未知右端。因此 116 是已确认的下限。±20 kb 仅是观察窗口，参考 AB740326.1 本身也只有 9,036 nt 且 RosAI 为部分片段；这些窗口都不能代表完整 BGC 边界。

邻域标记使用参考区段的七个 CDS 进行 BLASTP。一般门槛为 E≤1e-20、identity≥25%、query coverage≥70%、最佳 HSP 的 query 与 subject 跨度均≥70%；部分 RosAI 片段免除 subject 跨度要求。优先条件为：存在非目标蛋白的 RosD 偏好命中、RosAI/PKS 片段命中，以及至少两种其他参考标记。完整参数见 [marker_rules.json](evidence_all249/marker_rules.json)。这些是同源命中，尚不是经过确认的正交基因或底物特异性证据。

![参考与优先候选的局部邻域](figures/reference_context_comparison.png)

图中区段沿目标基因方向统一显示，虚线标示可观察区段边缘；颜色表示参考标记同源命中。图中基因排列只覆盖展示窗口。

## 4. TylI 改变了候选家族的解释

RosC 原始研究已指出其与 TylI 的近缘关系；后续研究还报告了 TylI 对 rosamicin 相关底物的交叉反应，因此 TylI 适合作为近缘功能比较参考，不能当作“完全无活性”的负对照。[RosC 原始研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC3591866/)、[交叉反应研究](https://pubmed.ncbi.nlm.nih.gov/28582504/)。

本轮加入 **TylI AAA21341.1，417 aa，Streptomyces fradiae T59235**。其历史记录使用 ORF1 注释；通过原始基因研究和明确列出 accession 的研究图注建立名称对应，而非仅凭通用 P450 产品名称认定。[原始基因研究](https://pubmed.ncbi.nlm.nih.gov/7984112/)、[accession 对应](https://pmc.ncbi.nlm.nih.gov/articles/PMC2774819/#F2)。

在同一批候选上比较 BLASTP bitscore，双方须满足 E≤1e-20、query coverage≥70% 和最佳 HSP query 跨度≥70%。某一参考分数超过另一参考的 1.05 倍时才记为偏好；其余记为边界。得到 **12 / 87 / 150** 条 RosC 偏好 / TylI 偏好 / 边界候选。分数规则用于发现范围问题，没有据此自动剔除序列或认证功能。

| 邻域优先候选 | 物种或菌株 | RosC / TylI bitscore | 综合解释 |
| --- | --- | --- | --- |
| WP_132399640.1 | Micromonospora sp. KC207 | 733 / 584 | 邻域与 RosC 偏好一致，优先扩展完整区段 |
| WP_271685481.1 | Streptomyces sp. ACA25 | 687 / 587 | 邻域与 RosC 偏好一致，优先核对途径与产物 |
| WP_366132118.1 | Streptomyces sp. NPDC049837 | 595 / 647 | TylI 偏好，需辨别相关 macrolide 途径 |
| MHW8160396.1 | Streptomyces sp. AM25 | 593 / 634 | 同上 |
| WP_210589271.1 | Streptomyces sp. GESEQ-35 | 583 / 660 | 同上 |
| WP_279561600.1 | unclassified Streptomyces | 583 / 639 | 同上 |
| WP_389094499.1 | unclassified Streptomyces | 579 / 627 | 同上 |
| WP_403909806.1 | Streptomyces sp. NPDC096136 | 578 / 628 | 同上 |
| WP_338673622.1 | Streptomyces sp. SCSIO30461 | 578 / 637 | 同上 |

因此，原邻域规则选出的 9 条优先候选中有 **7 条偏 TylI**。共有的 P450/PKS 与辅助标记组合不足以证明同一途径。两条证据较一致的候选仍只是优先审查对象。ACA25 文献提供菌株层面的 rosamycin 相关证据，但未把本候选基因的功能直接验证；KC207 文献提供基因组与次级代谢背景，也不能代替 RosC 功能验证。[ACA25 研究](https://link.springer.com/article/10.1134/S0026261723600313)、[KC207 研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC12187853/)。

另一个直接例子是 **WP_043472376.1 / RosC_H000010**：全长与 TylI 为 415/417 位相同，仅 TylI 编号 10、11 的 K/P 对应候选 N/G；裁剪后的 395 列完全相同，树距离为零。不能把树投影相同外推成全长相同。差异表见 [full_length_differences.tsv](integrated_review/WP_043472376.1_vs_TylI_full_length_differences.tsv)。

## 5. 树分析的完成状态和解释

<!-- FORMAL_TREE_STATUS_START -->
正式 IQ-TREE 2.4.0 仍在 ModelFinder 计算中。输入为 251 × 395，参数为 `-m MFP -B 1000 -alrt 1000 -T AUTO -ntmax 4 -seed 20261118`。2026-11-24 的运行在模型选择过程中中断；2026-11-25 核对进程、输入与二进制哈希后，以完全相同的命令复用原模型缓存继续。初次日志与缓存保留于 `phylogeny/attempt1_snapshot.*`。当前不报告未经完成与核验的正式分支支持度。
<!-- FORMAL_TREE_STATUS_END -->

相同 251 × 395 输入的 FastTree 探索树已完成。包含 9 条邻域优先候选与 RosC 参考的最小无根分裂一侧有 16 个成员，SH-like 支持度为 0.877；L176 对应稳定的 24 条序列不构成单独分裂。加入 TylI 后，252 条序列独立 L-INS-i 重比对并投影到 395 列；包含 RosC 和 TylI、排除 RosD 的最小分裂一侧为 17 个成员，SH-like 支持度 0.887。这里描述的是无根分裂，未把 RosD 指定为外群；支持度也不等于功能相同。

数据：[251 条 FastTree 审核](tree_review_fasttree/summary.json)、[252 条补充树与摘要](functional_comparator/TylI_comparator_20261125/summary.json)、[252 条 Newick](functional_comparator/TylI_comparator_20261125/tree252.nwk)。252 条补充分析另有 subrun ID，未改变 251 条正式树输入。

## 6. MIBiG 与参考来源已直接比较

参考来自 **M. rosaria / AB740326.1 / BAM35932.1、BAM35933.1**；MIBiG BGC0002086.3 关联 **M. carbonacea / CP058322.1:1361829..1422030**。保存的 MIBiG 元数据质量标记为 `questionable`，不将其视为已认证的完整功能证据。

| 比较 | 参考 / MIBiG 长度 | 同时有残基的配对 | 相同 / 替换 | 单侧残基 |
| --- | --- | --- | --- | --- |
| RosC vs QLD23833.1 | 405 / 410 | 405 | 353 / 52 | MIBiG 侧额外 5 个 |
| RosD vs QLD23834.1 | 403 / 402 | 402 | 338 / 64 | 参考侧额外 1 个 |

全局 BLOSUM62 对齐采用 gap open −10、extend −0.5，并保存第一条最优对应。RosC 的九个检查位置在本次配对中编号和氨基酸恰好相同，但不能据此外推整个蛋白相同。见 [来源比较摘要](evidence/source_split_summary.json) 和 [逐残基映射](evidence/MIBiG_reference_residue_mapping.tsv)。

## 7. 核验、复现和下一步

已核验冻结输入、研究包哈希、250/251/252 条序列保留、诊断投影、树 mask、原始残基索引对应、独立整数阈值 Neff、741 条原始下载记录哈希、248 个候选实例及 249 条综合表。原研究包 5 项测试通过；新增 CDS 翻译测试覆盖反向链、替代起始密码子和部分 CDS 等情况。完整状态以 [validation_summary.json](validation/validation_summary.json) 为准。

主要软件为 MAFFT 7.490、BLASTP 2.12.0+、FastTree 2.2.0、IQ-TREE 2.4.0。实际命令、运行时间、软件来源与输入哈希分别保留在 `execution_status.json`、各子分析 `execution.json`、`provenance/` 和下载 manifest 中。IQ-TREE 来自 [官方版本发布页](https://github.com/iqtree/iqtree2/releases/tag/v2.4.0)，使用方法参见 [官方文档](https://iqtree.github.io/doc/Command-Reference)。

从 BEEP 根目录在已有 WSL 科研环境中复核已完成数据：

```bash
python3 rosc_project/coevolution/scripts/integrate_stage2_review.py
python3 rosc_project/coevolution/scripts/validate_stage2_run.py
```

若正式树尚未完成，只能使用验证脚本的 `--allow-pending-tree` 明确生成部分核验状态。原始运行脚本对已有结果设有保护；完整重跑应使用新 run 目录，不能对当前冻结基线覆盖执行。压缩包保留目录结构和原始证据，已有日志中的绝对路径表示当次实际执行位置。

下一轮应先扩展 KC207、ACA25 的可用邻域，并与有实验功能的相关 macrolide P450/途径参考逐条比较；对其余 7 条邻域优先但 TylI 偏好的候选，检查产物类型、基因顺序和同源基因组合。缺失坐标和 contig 截断保留为不确定证据。随后定义可审计的功能范围，另建 curated 集合、重新检查 FG loop 对应与最终去重/Neff，再决定能否运行 MIp/DCA。

目前没有因 L176 的字母、属名、预期结果或凑足 Neff 而筛选序列，也没有新建共进化残基排名。**下一步需要解决功能家族范围与 FG loop 对应，才具备解释 RosC 共进化信号的依据。**
