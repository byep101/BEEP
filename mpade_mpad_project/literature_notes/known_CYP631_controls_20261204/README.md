# 文献命名的 CYP631 单域对照

2026-12-04 核查。[Hansen 等（2012）](https://journals.asm.org/doi/10.1128/AEM.07955-11) 将 TSTA_060710 和 SNOG_06679 分别列为 CYP631B4、CYP631C2，并讨论其附近的水解酶和 PKS。这些证据支持家族与基因座对照；不能据此认定二者与 MpaD 有相同底物特异性或相同产物。

| 论文中的基因座 | CYP 命名 | 当前取回的 RefSeq | 长度 | 核对依据 |
| --- | --- | --- | ---: | --- |
| TSTA_060710 | CYP631B4 | XP_002339966.1 | 523 aa | UniProt B8LUA7 的 gene/RefSeq 交叉引用，以及 NCBI 蛋白记录的 locus_tag |
| SNOG_06679 | CYP631C2 | XP_001797041.1 | 376 aa | NCBI 蛋白记录的 locus_tag；记录物种名为 Parastagonospora nodorum SN15，论文使用 Phaeosphaeria nodorum |

SNOG_06679 的 EAT86510.2 与 XP_001797041.1 序列 SHA256 相同，只代表一个序列样本。精确序列和版本对应见 `literature_locus_records.gp`、`control_accession_evidence.json`。长度差异需按真实序列检验，不因论文提及而豁免数值、结构域或锚点 QC。

这些记录独立于 `round1_stage1_01` 默认入组分析保存。只有与候选 accession/version 和序列精确对应、且符合其余 QC 时，才可在新的 review 运行目录中使用 `include_single`；未对其他相似单域候选批量赋予同一证据。
