"""Write a result-based report and an auditable shortlist for follow-up curation."""
import csv
import hashlib
import json
import re
from collections import Counter, defaultdict
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
RUN = BASE/'round1_stage1_01'
OUT = RUN/'analysis'


def table(path):
    with path.open(newline='') as f:
        return list(csv.DictReader(f,delimiter='\t'))


def main():
    decision = json.loads((OUT/'decision.json').read_text())
    validation = json.loads((RUN/'independent_validation.json').read_text())
    assert validation['status']=='PASS'
    candidates = table(OUT/'candidates.tsv')
    rows = {r['accession']:r for r in candidates}
    row_qc = table(OUT/'row_qc.tsv') if (OUT/'row_qc.tsv').exists() else []
    screens = Counter(r['screen'].split(':')[0] for r in candidates)
    arch = Counter(r['architecture'] for r in candidates)
    search = json.loads((RUN/'url_api/search_record.json').read_text())
    retrieval = json.loads((RUN/'full_sequence_validation.json').read_text())
    domain_control = json.loads((RUN/'reference_domain_control/result.json').read_text())
    N,L = decision['N'],decision['L']
    neff,ratio = decision['Neff'],decision['Neff_over_L']
    pending = [r for r in candidates if r['architecture']=='D_only_candidate' and r['screen']=='unresolved_scope']
    with (RUN/'pending_single_domain.tsv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(candidates[0]) if candidates else ['accession'],delimiter='\t')
        w.writeheader();w.writerows(pending)
    weights = table(OUT/'weights.tsv') if (OUT/'weights.tsv').exists() else []
    species = defaultdict(lambda:dict(N=0,weight=0.0))
    for row in weights:
        title = rows[row['id']]['annotation'] if row['id'] in rows else '[reference Penicillium brevicompactum]'
        names = re.findall(r'\[([^\[\]]+)\]',title)
        name = names[-1] if names else 'annotation lacks bracketed organism'
        species[name]['N']+=1;species[name]['weight']+=float(row['weight'])
    with (RUN/'taxonomic_weight_summary.tsv').open('w',newline='') as f:
        w=csv.writer(f,delimiter='\t');w.writerow(['organism_from_annotation','N','sum_weight'])
        for name,values in sorted(species.items(),key=lambda x:-x[1]['weight']):
            w.writerow([name,values['N'],values['weight']])
    metrics = f'N = {N}，L = {L}，Neff = {neff:.9f}，Neff/L = {ratio:.9f}' if neff is not None else f'N = {N}，L = {L}；未获得有效 Neff'
    counts = '\n'.join(f'| {key} | {value} |' for key,value in sorted(screens.items()))
    architecture = '\n'.join(f'| {key} | {value} |' for key,value in sorted(arch.items()))
    qc = Counter(r['status'].split(':')[0] for r in row_qc)
    qc_table = '\n'.join(f'| {key} | {value} |' for key,value in sorted(qc.items()))
    final_arch = decision.get('final_architecture_counts',{})
    outcome = ('本模型达到项目预设的探索性深度门槛，可作为下一步 MIp/DCA 的固定输入。'
               if decision['decision']=='GO' else
               '当前模型未达到探索性评分门槛。本轮保留有效 MSA、权重和筛选证据，MIp/DCA 暂缓。')
    report = f'''# MpaD 第一阶段结果（2026-12-04，日本时间）

判定 **{decision['decision']}**。{metrics}。{outcome}

这是 DAA35181.1 融合参考 52–501 位的 **MpaD-like P450 核心区暂定同源集**。52–501 来自 [SWISS-MODEL 两个公开模型](https://swissmodel.expasy.org/repository/uniprot/I7LRH3) 覆盖范围 52–502 和 21–501 的交集（2026-12-04 核对），是固定的可比较窗口，不是天然结构域边界的实验定论。本轮没有分析融合蛋白全长或 P450–水解酶域间共进化，也未将同源性直接解释为 MpaD 功能相同。

## 本轮输入和检索

- 来源 ZIP 已原样保存至 `../toolkit_stage1_20261204/source.zip`，原始脚本保持不变；`source.json` 记录其 SHA256。
- 融合参考为 DAA35181.1，853 aa；与 BK008023.1 CDS translation 一致。旧 ADY00131.1 仅作注释对照；ADY00132.1 与融合坐标 593–853 完全一致。
- 原目录只有参考和零字节的搜索输出。本次 BLAST+ 2.12.0 客户端无输出后终止，改用 [NCBI 官方 URL API](https://blast.ncbi.nlm.nih.gov/doc/blast-help/urlapi.html)。过程保留在 `resumption_audit.json`、`search.json` 和 `url_api/`。
- RefSeq Protein，Fungi `txid4751[ORGN]`，E-value ≤ 1e-20，SEG 开启（mL），最多 500 个目标；BLOSUM62、word size 3、gap costs 11/1、composition-based statistics 2。RID `{search['RID']}`。实际请求和服务端参数、数据库统计均已保存。
- 本次取回 **{decision['retrieved']} 条完整蛋白**；命中上限截断：**{search['truncated_at_limit']}**。完整序列通过 NCBI `{retrieval['method']}` 下载，按 accession.version 和 XML 全长逐条核验；联系邮箱单独本地保存并排除出 Git。原始 XML2 保留，供原脚本读取的 XML1 是字段保真的归一化副本。
- Pfam **37.0** 完整发布库已通过官方 MD5 和 gzip 完整性校验，仅提取 PF00067、PF00753。发布文件为 [EBI 固定版本](http://ftp.ebi.ac.uk/pub/databases/Pfam/releases/Pfam37.0/)，哈希见 `../resources/pfam37/provenance.json`。当前版单模型探针未用于本轮分析。
- 参考阳性对照通过；HMM envelope 为 PF00067 `{domain_control['envelopes']['PF00067']}`、PF00753 `{domain_control['envelopes']['PF00753']}`，锚点均在 P450 envelope 内。HMM envelope 只表示模型覆盖，不等于完整天然结构域边界，也不替代旧 MpaE 序列 593–853 的坐标对照。

## 筛选和比对

最优 bitscore HSP identity 25–95%，E-value ≤ 1e-20；单 HSP 查询跨度和多 HSP query 覆盖并集均 ≥70%（分母 450）。完整蛋白不得含终止符，非标准氨基酸 ≤1%。HMMER 使用 `--cut_ga`；默认仅纳入同链、顺序正确、互不重叠的单个 P450 和单个水解酶域，且 HSP subject 跨度至少 70% 位于 P450 envelope。单 P450 候选须有独立证据才可纳入。

完整蛋白先精确去重；每条候选只贡献一个 P450 片段，MAFFT `--auto --thread 4`，再投影到参考非 gap 列。E364、R367、C449 任一缺失或不符即删行；行有效覆盖和列占有率均 ≥70%；投影精确去重并迭代至稳定。

架构统计（全部命中）：

| 架构 | 条数 |
| --- | ---: |
{architecture}

入组前筛选：

| 结果 | 条数 |
| --- | ---: |
{counts}

比对后行 QC（含参考）：

| 结果 | 条数 |
| --- | ---: |
{qc_table}

最终非参考行架构：`{json.dumps(final_arch,ensure_ascii=False)}`。融合背景和经独立证据支持的单域序列分别记账；没有自动纳入待定单域序列。

## 权重与阶段判定

共同有效位置 ≥0.70L、共同位置 identity ≥0.80 时为邻居；每行计入自身，wᵢ = 1/邻居数，Neff = Σwᵢ。使用未四舍五入的 Neff/L 判定，需 N ≥2、锚点/QC 合格、L ≥315 且 Neff/L ≥0.30 才为 GO。

**{metrics}。判定 {decision['decision']}；理由：`{decision['reason']}`。**

`independent_validation.json` 已独立核验原始与归一化 HSP、一致的完整 FASTA、参考编号、行列阈值、锚点、去重、邻居图、每行权重和阶段判定；`analysis/SHA256SUMS` 全部匹配。生物学功能归属仍需独立的系统发育和 BGC 证据。

## 交付入口与后续

- `analysis/decision.json`：未四舍五入的指标与 GO/HOLD。
- `analysis/candidates.tsv`、`row_qc.tsv`：逐条入组与剔除原因。
- `analysis/aligned.faa`、`model.faa`、`columns.tsv`：全比对、最终模型、融合坐标与模型列映射。
- `analysis/weights.tsv`：每行邻居数与权重。
- `pending_single_domain.tsv`：{len(pending)} 条通过入组前数值/序列检查但缺少单域入组证据的候选，仅供后续核查，不属于最终模型。
- `taxonomic_weight_summary.tsv`：由蛋白注释提取的物种名称和权重贡献，用于选择多样化补样；并非独立的分类鉴定。
- `full_sequence_validation.json`、`url_api/`、`independent_validation.json`、`DELIVERABLE_SHA256SUMS`：来源、下载、独立复核和交付哈希。

{'下一步对固定模型做探索性 MIp/DCA，并记录优化收敛状态和方法敏感性。' if decision['decision']=='GO' else '下一轮优先核实单域候选的 CYP631 分支定位或同源文献，以及融合候选的系统发育/BGC 证据，再补充多样化独立序列。新证据和扩展搜索应建新运行目录；保留本轮固定窗口和锚点，不通过缩短窗口或放宽锚点达标。'}

## 复核与恢复命令

在 WSL 的 BEEP 根目录运行：

```bash
python3 mpade_mpad_project/coevolution/scripts/test_stage1.py
python3 mpade_mpad_project/coevolution/scripts/validate_stage1.py
cd mpade_mpad_project/coevolution/round1_stage1_01/analysis
sha256sum -c SHA256SUMS
```

`run_stage1.py` 能从已存在 RID 恢复下载和分析；不会重复提交搜索。已完成的 `analysis/` 不覆盖。`search_url_api.py submit` 只用于新目录和明确的新一批搜索。
'''
    (RUN/'README_FINAL.md').write_text(report,encoding='utf-8')
    state=json.loads((RUN/'execution_status.json').read_text())
    state.update(status='VALIDATED_STAGE1_COMPLETE',decision=decision['decision'],MIp_DCA_run=False)
    (RUN/'execution_status.json').write_text(json.dumps(state,indent=2)+'\n')
    paths=[p for p in RUN.rglob('*') if p.is_file() and p.name!='DELIVERABLE_SHA256SUMS']
    (RUN/'DELIVERABLE_SHA256SUMS').write_text(''.join(
        f'{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.relative_to(RUN).as_posix()}\n' for p in sorted(paths)))
    print(metrics,decision['decision'])


if __name__=='__main__':
    main()
