# RosC 第一轮同源序列 MSA 与 Neff 分析

2026-11-16（Asia/Tokyo）完成操作手册 v1.0 规定的第一阶段。冻结模型为 **250 条序列 × 382 个 RosC 参考位点，Neff = 136.117385，Neff/L = 0.356328**。达到项目 0.30 规划阈值，但 RosC 同功能/直系同源、系统发育和 BGC 邻域尚未验证，结论为 **HOLD 生物学解释与后续 MIp/DCA**。本轮未运行 MIp 或 DCA。

**重要位点限制：L176 的占有率为 60.4%，按固定的 70% 阈值剔除，不在最终模型中。** 完整 MSA 仍包含该位置；不能把它在后续模型中没有分数解释为不重要，也不能把通过 motif 初筛当作 RosC 家族纯度的证据。

## 结果

| 环节 | 结果 |
|---|---:|
| ClusteredNR 检索命中并取回完整蛋白 | 250 |
| 完整序列精确去重后的候选 | 250 |
| RosC/RosD 双参考初筛通过的暂定候选 | 249 |
| RosD-preferred 或分数边界待审 | 0 |
| 数值 QC 排除 | 1 |
| 加入 RosC 参考后的完整 MSA | 250 × 697 |
| motif / 序列 coverage 排除 | 0 |
| 低占有率参考列排除 | 23 |
| 最终 focus MSA | 250 × 382 |
| Neff | 136.1173853923854 |
| Neff/L | 0.35632823401148006 |
| 邻居数范围（包含自身） | 1–13 |

唯一数值 QC 排除项为 `WP_396890668.1`（`RosC_H000001`），RosC identity = 99.753%，超过手册固定的 95% 上限。BAM35932.1 仍作为独立参考加入。保留候选的 RosC identity 为 38.614–86.881%，真实本地 `qcovs` 为 86–100%；249 条均有可比较的 RosD 显著命中，并满足 RosC bitscore > 1.05 × RosD bitscore。没有被分到 RosD-preferred/模糊组，不代表已经排除其他 P450 旁系同源或异功能混入。

候选来自多个放线菌类群，不能视作已确认的 RosC ortholog set。逐条 accession、原始描述、序列哈希和保留状态见 [候选来源表](05_qc/candidate_provenance.tsv)。

## 参考与位点映射

正式输入取自项目 `data/raw/ncbi/`，不是工具包测试 FASTA。RosC BAM35932.1 为 405 aa，RosD BAM35933.1 为 403 aa；二者分别与 AB740326.1 的蛋白 translation 和 CDS 独立翻译完全一致。原始参考文件 SHA256 在计算前后保持一致。

参考编号固定为 `RosC_REF_BAM35932.1`。MIBiG 的 M. carbonacea / CP058322.1 与这里的 M. rosaria / AB740326.1 作为不同来源记录，未合并替换。

| RosC 参考位点 | 最终模型列（1-based） | 占有率 | 状态 |
|---|---:|---:|---|
| P107 | 94 | 100% | 保留，观察位点 |
| L176 | — | 60.4% | 低占有率剔除，完整 MSA 中仍可追踪 |
| S248 | 228 | 100% | 保留，观察位点 |
| S254 | 234 | 100% | 保留，观察位点 |
| V277 | 257 | 100% | 保留，观察位点 |
| E283 | 263 | 100% | motif 锚点，全部为 E |
| R286 | 266 | 100% | motif 锚点，全部为 R |
| I319 | 299 | 100% | 保留，观察位点 |
| C354 | 334 | 100% | motif 锚点，全部为 C |

低占有率剔除的 RosC 位点：4–14、41、77、175–180、185、390–392。观察位点没有被设为必须与参考相同的过滤条件。完整映射见 [column_map.tsv](04_prepare/column_map.tsv)，位点残基分布见 [benchmark_site_QC.tsv](05_qc/benchmark_site_QC.tsv)。

## 冻结方法与检索来源

- 正向 query：公开参考 BAM35932.1 全长；数据库 `clustered_nr`，分类限制 `txid201174[ORGN]`（Actinomycetota）。RID：`FMMKXJ5W014`。提交时间：2026-11-16 09:46:53 JST。
- NCBI BLAST URL API：blastp、最多 250 命中、E-value 1e-20、BLOSUM62、gap 11/1、word size 3、composition statistics 2、remote FILTER=F。原始服务端 XML 复核了数据库与分类限制，服务端版本为 BLASTP 2.17.0+。
- 原始 CSV 第 13 列与 XML 的 percent positives 250/250 一致，因此未把它当作 coverage。完整蛋白由 NCBI EFetch 分批获取，250/250 accession 与长度均核对通过。XML/CSV/FASTA 均原样保存于 `01_search/`。
- 本地 BLAST+ 2.12.0+ 使用原工具包设置（包括 `-seg yes`），分别对 RosC 和 RosD 比对全部候选。明确输出 `qcovs` 与 `ppos`；RosC 最佳 HSP 的 identity 25–95%、E-value ≤1e-20、span ≥70%，且 `qcovs` ≥70%、长度比 0.75–1.25、非标准氨基酸 ≤1%。
- MAFFT 7.490：250 条输入按手册使用 `--auto --thread 4`；实际选择 FFT-NS-i。按 RosC 非 gap 列投影，检查 E283/R286/C354，执行 coverage/occupancy ≥70%、最终投影精确去重及稳定性迭代。
- Neff：共同有效标准氨基酸位点 ≥0.7L 且这些位点 identity ≥0.8 为邻居，包含自身，权重为 1/邻居数。对最终 250×382 模型重新计算，未截断序列集。
- 实现：使用用户提供的 `RosC_Stage1_Toolkit_v1.zip` 原始代码，包内 6 个文件的 SHA256 全部通过。附加脚本仅完成检索、参考校验、运行记录及独立审计。
- 执行环境：现有 WSL Ubuntu-22.04 / Python 3.10.12；Biopython 1.79 用于独立参考核对。计算与输出位于当前 Windows 仓库的 WSL 挂载路径；未另建 Linux 工作树。该存储位置与手册的性能建议不同，分析参数未改变。

检索采用自动化接口代替手动网页导出；参数和原始返回均保存。第一批已达到深度规划目标，本轮没有扩大到 500–1000 条，也没有引入 TamI/TxtC broad-P450 历史候选集。

## 验证与交付

原工具包 smoke test 和 mock integration test 均通过。另用不导入工具包计算函数的审计程序，对真实数据独立复算全部邻居数与权重，验证筛查分类、MSA 原序列完整性、参考投影、占有率、motif、坐标、Neff 和哈希，结果为 PASS。合成测试仅验证程序行为，生物学验证仍未完成。

- [Neff 与参数汇总](05_qc/Neff_QC_summary.json)
- [双参考筛查汇总](02_intake/screen/screen_summary.json)与[逐条筛查审计](02_intake/screen/screen_audit.tsv)
- [完整 MSA](03_msa/RosC_full_MSA.faa)与[冻结 focus MSA](04_prepare/focus_cov70.faa)
- [权重表](04_prepare/sequence_weights.tsv)、[weights.txt](04_prepare/weights.txt)、[序列排除表](05_qc/exclusion_audit.tsv)（本轮仅表头，表示无此阶段序列排除）
- [独立验证](05_qc/independent_validation.json)、[参考验证](00_reference/reference_validation.json)
- [运行 manifest](run_manifest.json)、[执行命令与退出码](execution_status.json)、[文件 SHA256 清单](frozen_sha256.tsv)

`RosC_stage1_review_bundle.zip` 收纳上述主要审计产物、报告和来源 manifest，原始检索记录及工具包仍保存在本 run / 相邻工具包目录。所有已有 RosC raw、TamI 和 TxtC 数据保持不变。

## 下一阶段入口

当前决策为 **HOLD**，不是“未找到同源”，也不是 DCA 可靠性证明。后续先审查 RosC/RosD 和其他 P450 的系统发育分群、候选基因邻域与 AB740326.1 的 rosC/rosD/rosAI 关系；将 MIBiG CP058322.1 单列比较。优先检查 FG-loop 的 175–180 邻域、L176 对齐稳定性及家族组成，不为保留 L176 降低本轮阈值。

在可信家族范围和对齐稳定性得到支持后，以新的 run ID 冻结 curated MSA、重算 Neff，再制定 MIp/DCA 与空模型/优化检查参数；若需扩充，优先不同分支的 RosC-preferred 代表 query，并继续双参考筛查。

方法入口：[NCBI BLAST URL API](https://blast.ncbi.nlm.nih.gov/doc/blast-help/urlapi.html)、[NCBI 使用规范](https://blast.ncbi.nlm.nih.gov/doc/blast-help/developerinfo.html)、[MAFFT 算法说明](https://mafft.cbrc.jp/alignment/software/algorithms/algorithms.html)。
