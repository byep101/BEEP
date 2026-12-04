# MpaD UniProt 补充批次：AndK 证据排除后

2026-12-04 完成并独立复核。**HOLD**：N=8，L=446，Neff=4.16666666667，Neff/L=0.0093423019432。

| 输入/筛选阶段 | 数量 |
| --- | ---: |
| UniProt 双域注释完整记录（含一条融合参考） | 21 |
| 本地 BLAST 在声明参数下产生的命中 | 15 |
| 通过入组前筛选的非参考序列 | 8 |
| 最终模型总行数（含参考） | 8 |
| 最终保留列 | 446 / 450 |

来源为 UniProtKB **2026_04**（发布日 2026-11-04），查询 `taxonomy_id:4751 AND xref:pfam-PF00067 AND xref:pfam-PF00753`。HTTP 总数为 21，已取得全部记录、完整序列和序列版本，无分页截断。I7LRH3 与融合参考 DAA35181.1 全序列完全相同，不能重复计数。

这不是 RefSeq 远程 BLAST 批次。先按注释取得候选，再本地 BLAST；使用固定 `-dbsize 1000000000000`、E-value 1e-20、SEG yes，其余标准 BLASTP 参数。这个声明的有效数据库大小不是实测的 RefSeq 数据库大小。原始本地 XML 未改写数据库或 ID；UniProt accession 与 sequence version 单独保存，不伪造 NCBI accession.version。对应参数和来源见 `search.json`。

两版使用相同的固定 Pfam 37.0、原始工具中的质量、架构、锚点、行列筛选、去重和权重算法。P450 比较窗口是融合坐标 **52–501**；HMM envelope 和可比较窗口均不视为实验天然边界。邻居定义为共同有效位置 ≥70%L 且共同位置 identity ≥80%，wᵢ=1/邻居数。GO 需 N≥2、L≥315、锚点/QC 通过且 Neff/L≥0.30。

本运行仅新增 `review.tsv` 的一条证据排除：A0A097ZPE4（AndK）。UniProt reviewed FUNCTION 的 ECO:0000269 引用 PMID:25216349 / DOI:10.1021/ja508127q，支持其 anditomin 途径归属。原本的双域筛选会纳入它，说明架构和相似性不能证明 MpaD 功能特异性。输入复用及哈希见 `derivation.json`。

两版中 A0A9P8M3P9 均因锚点不符剔除。保留其他条目也不等于已验证其 MpaD 功能；尤其自动注释的酶名仍待系统发育和 BGC 证据复核。

**当前信息深度不足，未生成 MIp/DCA 或突变优先级。** 本模型若按当前 L 达到 0.30，需要 Neff≥133.800。21 条注释池即使全部合格且独立，在最低 L=315 时的 Neff/L 上界也只有 0.06667；该上界不是实测 Neff，也不代表自然界同源蛋白总数。

结果入口：`analysis/decision.json`、`analysis/candidates.tsv`、`analysis/row_qc.tsv`、`analysis/aligned.faa`、`analysis/model.faa`、`analysis/columns.tsv`、`analysis/weights.tsv`。`model_audit.json` 对模型投影、去重、三个锚点、行列占有率、所有邻居、权重和判定独立重算通过。`analysis/SHA256SUMS` 和本目录的 `SHA256SUMS` 分别校验分析文件和冻结交付。

复核命令（WSL 的 BEEP 根目录）：

```bash
python3 mpade_mpad_project/coevolution/scripts/audit_model.py mpade_mpad_project/coevolution/supplement_uniprot_reviewed_20261204
cd mpade_mpad_project/coevolution/supplement_uniprot_reviewed_20261204
sha256sum -c SHA256SUMS
```

来源原始池、完整 JSON、查询响应头和未命中条目列表见 `../supplement_uniprot_20261204/`。
