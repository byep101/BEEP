# MpaD 第一阶段结果（2026-12-04，日本时间）

判定 **HOLD**。N = 8，L = 445，Neff = 3.000000000，Neff/L = 0.006741573。当前模型未达到探索性评分门槛。本轮保留有效 MSA、权重和筛选证据，MIp/DCA 暂缓。

这是 DAA35181.1 融合参考 52–501 位的 **MpaD-like P450 核心区暂定同源集**。52–501 来自 [SWISS-MODEL 两个公开模型](https://swissmodel.expasy.org/repository/uniprot/I7LRH3) 覆盖范围 52–502 和 21–501 的交集（2026-12-04 核对），是固定的可比较窗口，不是天然结构域边界的实验定论。本轮没有分析融合蛋白全长或 P450–水解酶域间共进化，也未将同源性直接解释为 MpaD 功能相同。

## 本轮输入和检索

- 来源 ZIP 已原样保存至 `../toolkit_stage1_20261204/source.zip`，原始脚本保持不变；`source.json` 记录其 SHA256。
- 融合参考为 DAA35181.1，853 aa；与 BK008023.1 CDS translation 一致。旧 ADY00131.1 仅作注释对照；ADY00132.1 与融合坐标 593–853 完全一致。
- 原目录只有参考和零字节的搜索输出。本次 BLAST+ 2.12.0 客户端无输出后终止，改用 [NCBI 官方 URL API](https://blast.ncbi.nlm.nih.gov/doc/blast-help/urlapi.html)。过程保留在 `resumption_audit.json`、`search.json` 和 `url_api/`。
- RefSeq Protein，Fungi `txid4751[ORGN]`，E-value ≤ 1e-20，SEG 开启（mL），最多 500 个目标；BLOSUM62、word size 3、gap costs 11/1、composition-based statistics 2。RID `H4B37NZA014`。实际请求和服务端参数、数据库统计均已保存。
- 本次取回 **500 条完整蛋白**；命中上限截断：**True**。完整序列通过 NCBI `public sequence viewer GET` 下载，按 accession.version 和 XML 全长逐条核验。原始 XML2 保留，供原脚本读取的 XML1 是字段保真的归一化副本。
- Pfam **37.0** 两个模型 PF00067、PF00753 来自此前已核验完整发布库的归档。本次复用归档模型，并在独立审计中逐字节对照。发布文件为 [EBI 固定版本](http://ftp.ebi.ac.uk/pub/databases/Pfam/releases/Pfam37.0/)，哈希见 `../resources/pfam37/provenance.json`。当前版单模型探针未用于本轮分析。
- 参考阳性对照通过；HMM envelope 为 PF00067 `[[33, 494]]`、PF00753 `[[558, 685]]`，锚点均在 P450 envelope 内。HMM envelope 只表示模型覆盖，不等于完整天然结构域边界，也不替代旧 MpaE 序列 593–853 的坐标对照。

## 筛选和比对

最优 bitscore HSP identity 25–95%，E-value ≤ 1e-20；单 HSP 查询跨度和多 HSP query 覆盖并集均 ≥70%（分母 450）。完整蛋白不得含终止符，非标准氨基酸 ≤1%。HMMER 使用 `--cut_ga`；默认仅纳入同链、顺序正确、互不重叠的单个 P450 和单个水解酶域，且 HSP subject 跨度至少 70% 位于 P450 envelope。单 P450 候选须有独立证据才可纳入。

完整蛋白先精确去重；每条候选只贡献一个 P450 片段，MAFFT `--auto --thread 4`，再投影到参考非 gap 列。E364、R367、C449 任一缺失或不符即删行；行有效覆盖和列占有率均 ≥70%；投影精确去重并迭代至稳定。

架构统计（全部命中）：

| 架构 | 条数 |
| --- | ---: |
| D_only_candidate | 483 |
| fusion | 8 |
| unresolved | 9 |

入组前筛选：

| 结果 | 条数 |
| --- | ---: |
| blast_qc | 2 |
| keep | 7 |
| unresolved_scope | 491 |

比对后行 QC（含参考）：

| 结果 | 条数 |
| --- | ---: |
| kept | 8 |

最终非参考行架构：`{"fusion": 7}`。融合背景和经独立证据支持的单域序列分别记账；没有自动纳入待定单域序列。

## 权重与阶段判定

共同有效位置 ≥0.70L、共同位置 identity ≥0.80 时为邻居；每行计入自身，wᵢ = 1/邻居数，Neff = Σwᵢ。使用未四舍五入的 Neff/L 判定，需 N ≥2、锚点/QC 合格、L ≥315 且 Neff/L ≥0.30 才为 GO。

**N = 8，L = 445，Neff = 3.000000000，Neff/L = 0.006741573。判定 HOLD；理由：`Neff/L below 0.30`。**

`independent_validation.json` 已独立核验原始与归一化 HSP、一致的完整 FASTA、参考编号、行列阈值、锚点、去重、邻居图、每行权重和阶段判定；`analysis/SHA256SUMS` 全部匹配。生物学功能归属仍需独立的系统发育和 BGC 证据。

## 交付入口与后续

- `analysis/decision.json`：未四舍五入的指标与 GO/HOLD。
- `analysis/candidates.tsv`、`row_qc.tsv`：逐条入组与剔除原因。
- `analysis/aligned.faa`、`model.faa`、`columns.tsv`：全比对、最终模型、融合坐标与模型列映射。
- `analysis/weights.tsv`：每行邻居数与权重。
- `pending_single_domain.tsv`：482 条通过入组前数值/序列检查但缺少单域入组证据的候选，仅供后续核查，不属于最终模型。
- `taxonomic_weight_summary.tsv`：由蛋白注释提取的物种名称和权重贡献，用于选择多样化补样；并非独立的分类鉴定。
- `full_sequence_validation.json`、`url_api/`、`independent_validation.json`、`DELIVERABLE_SHA256SUMS`：来源、下载、独立复核和交付哈希。

下一轮优先核实单域候选的 CYP631 分支定位或同源文献，以及融合候选的系统发育/BGC 证据，再补充多样化独立序列。新证据和扩展搜索应建新运行目录；保留本轮固定窗口和锚点，不通过缩短窗口或放宽锚点达标。

## 复核与恢复命令

在 WSL 的 BEEP 根目录运行：

```bash
python3 mpade_mpad_project/coevolution/scripts/test_stage1.py
python3 mpade_mpad_project/coevolution/scripts/validate_stage1.py
cd mpade_mpad_project/coevolution/round1_stage1_01/analysis
sha256sum -c SHA256SUMS
```

`run_stage1.py` 能从已存在 RID 恢复下载和分析；不会重复提交搜索。已完成的 `analysis/` 不覆盖。`search_url_api.py submit` 只用于新目录和明确的新一批搜索。
