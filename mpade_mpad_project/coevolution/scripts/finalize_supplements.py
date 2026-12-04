"""Freeze completed supplementary cohorts and refresh the project navigation."""
import hashlib
import json
from pathlib import Path

BASE=Path(__file__).resolve().parents[1]


def main():
    names=['supplement_uniprot_20261204','supplement_uniprot_reviewed_20261204']
    decisions={n:json.loads((BASE/n/'analysis/decision.json').read_text()) for n in names}
    for name in names:
        run=BASE/name;d=decisions[name]
        assert json.loads((run/'model_audit.json').read_text())['status']=='PASS'
        reviewed='reviewed' in name
        report=f'''# MpaD UniProt 补充批次{'：AndK 证据排除后' if reviewed else '：默认架构筛选'}

2026-12-04 完成并独立复核。**{d['decision']}**：N={d['N']}，L={d['L']}，Neff={d['Neff']:.12g}，Neff/L={d['Neff_over_L']:.12g}。

| 输入/筛选阶段 | 数量 |
| --- | ---: |
| UniProt 双域注释完整记录（含一条融合参考） | 21 |
| 本地 BLAST 在声明参数下产生的命中 | {d['retrieved']} |
| 通过入组前筛选的非参考序列 | {d['admitted_before_msa']} |
| 最终模型总行数（含参考） | {d['N']} |
| 最终保留列 | {d['L']} / 450 |

来源为 UniProtKB **2026_04**（发布日 2026-11-04），查询 `taxonomy_id:4751 AND xref:pfam-PF00067 AND xref:pfam-PF00753`。HTTP 总数为 21，已取得全部记录、完整序列和序列版本，无分页截断。I7LRH3 与融合参考 DAA35181.1 全序列完全相同，不能重复计数。

这不是 RefSeq 远程 BLAST 批次。先按注释取得候选，再本地 BLAST；使用固定 `-dbsize 1000000000000`、E-value 1e-20、SEG yes，其余标准 BLASTP 参数。这个声明的有效数据库大小不是实测的 RefSeq 数据库大小。原始本地 XML 未改写数据库或 ID；UniProt accession 与 sequence version 单独保存，不伪造 NCBI accession.version。对应参数和来源见 `search.json`。

两版使用相同的固定 Pfam 37.0、原始工具中的质量、架构、锚点、行列筛选、去重和权重算法。P450 比较窗口是融合坐标 **52–501**；HMM envelope 和可比较窗口均不视为实验天然边界。邻居定义为共同有效位置 ≥70%L 且共同位置 identity ≥80%，wᵢ=1/邻居数。GO 需 N≥2、L≥315、锚点/QC 通过且 Neff/L≥0.30。

{'本运行仅新增 `review.tsv` 的一条证据排除：A0A097ZPE4（AndK）。UniProt reviewed FUNCTION 的 ECO:0000269 引用 PMID:25216349 / DOI:10.1021/ja508127q，支持其 anditomin 途径归属。原本的双域筛选会纳入它，说明架构和相似性不能证明 MpaD 功能特异性。输入复用及哈希见 `derivation.json`。' if reviewed else '默认筛选会纳入 AndK（A0A097ZPE4），它是有异途径功能文献的近缘比较对象。因此，此默认模型只是架构支持的宽泛 MpaD-like 同源集合，不可称为 MPA 特异的正交同源集。排除 AndK 的版本另存于 `../supplement_uniprot_reviewed_20261204/`，未覆盖本结果。'}

两版中 A0A9P8M3P9 均因锚点不符剔除。保留其他条目也不等于已验证其 MpaD 功能；尤其自动注释的酶名仍待系统发育和 BGC 证据复核。

**当前信息深度不足，未生成 MIp/DCA 或突变优先级。** 本模型若按当前 L 达到 0.30，需要 Neff≥{0.3*d['L']:.3f}。21 条注释池即使全部合格且独立，在最低 L=315 时的 Neff/L 上界也只有 0.06667；该上界不是实测 Neff，也不代表自然界同源蛋白总数。

结果入口：`analysis/decision.json`、`analysis/candidates.tsv`、`analysis/row_qc.tsv`、`analysis/aligned.faa`、`analysis/model.faa`、`analysis/columns.tsv`、`analysis/weights.tsv`。`model_audit.json` 对模型投影、去重、三个锚点、行列占有率、所有邻居、权重和判定独立重算通过。`analysis/SHA256SUMS` 和本目录的 `SHA256SUMS` 分别校验分析文件和冻结交付。

复核命令（WSL 的 BEEP 根目录）：

```bash
python3 mpade_mpad_project/coevolution/scripts/audit_model.py mpade_mpad_project/coevolution/{name}
cd mpade_mpad_project/coevolution/{name}
sha256sum -c SHA256SUMS
```

{'来源原始池、完整 JSON、查询响应头和未命中条目列表见 `../supplement_uniprot_20261204/`。' if reviewed else '原始池来源：[UniProtKB 查询](https://rest.uniprot.org/uniprotkb/search?query=%28taxonomy_id%3A4751%20AND%20xref%3Apfam-PF00067%20AND%20xref%3Apfam-PF00753%29&format=tsv&size=500)。'}
'''
        (run/'README.md').write_text(report,encoding='utf-8')
        paths=[p for p in run.rglob('*') if p.is_file() and p!=run/'SHA256SUMS']
        (run/'SHA256SUMS').write_text(''.join(f'{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.relative_to(run).as_posix()}\n' for p in sorted(paths)))
    mainrun=BASE/'round1_stage1_01'
    search=json.loads((mainrun/'url_api/search_record.json').read_text())
    if (mainrun/'analysis/decision.json').exists():
        md=json.loads((mainrun/'analysis/decision.json').read_text())
        maintext=f"{md['decision']}；N={md['N']}，L={md['L']}，Neff={md['Neff']}。见 [主批次结果](round1_stage1_01/README_FINAL.md)。"
    else:
        maintext=f"尚未获得完整搜索结果，无有效阶段判定。RID `{search['RID']}`，状态 `{search['status']}`，最后查询 UTC `{search.get('last_checked_utc')}`。"
    index=f'''# MpaDE / MpaD 共进化分析

2026-12-04：参考、固定版模型和补充批次分析已完成。已完成批次均为 **HOLD（独立信息不足）**；未生成 MIp/DCA。

| 批次 | 来源与范围 | N | L | Neff | Neff/L | 判定 |
| --- | --- | ---: | ---: | ---: | ---: | --- |
'''
    for name,d in decisions.items():
        label='UniProt，排除有异途径证据的 AndK' if 'reviewed' in name else 'UniProt，默认双域筛选（含 AndK）'
        index+=f"| [{label}]({name}/README.md) | 双域注释补充池 | {d['N']} | {d['L']} | {d['Neff']:.6f} | {d['Neff_over_L']:.8f} | {d['decision']} |\n"
    index+=f'''
RefSeq 主批次：{maintext}

融合主参考 DAA35181.1 为 853 aa，固定比较窗口 52–501；E364、R367、C449 三个锚点不可放宽。Pfam 37.0 原始库已通过官方 MD5 和 gzip 校验；参考的 PF00067 envelope 33–494、PF00753 envelope 558–685，顺序与锚点阳性对照通过。HMM envelope 不等于完整天然域边界。

本轮最直接的限制是同源多样性。双域注释与序列相似性也不能证明 MPA 特异功能：AndK 是已发现的实例；自动注释的其他条目还需审查。

下一步先取回 RefSeq 主批次，核实单域候选的 CYP631 家族证据与 BGC 背景，按独立序列补样并在新运行目录重算。两个已定位的文献单域对照见 [CYP631 对照说明](../literature_notes/known_CYP631_controls_20261204/README.md)：TSTA_060710 / XP_002339966.1（CYP631B4），SNOG_06679 / XP_001797041.1（CYP631C2）。相同基因座的 EAT86510.2 不重复计数。

原 ZIP 和未修改工具在 `toolkit_stage1_20261204/`。新增执行脚本在 `scripts/`，NCBI 联系邮箱只在 Git 忽略的本地文件中保存。手册仅作为方法背景；所有判定来自本地实际输出和独立复核。
'''
    (BASE/'README.md').write_text(index,encoding='utf-8')
    print('Supplement reports, checksums and project index refreshed')


if __name__=='__main__':
    main()
