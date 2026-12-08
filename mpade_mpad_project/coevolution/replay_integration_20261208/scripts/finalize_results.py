"""Write the integrated scientific report from independently checked results."""
import importlib.metadata
import json
from pathlib import Path
import pandas as pd

RUN=Path(__file__).resolve().parents[1];BASE=RUN.parent


def main():
    audit=json.loads((RUN/'results/audit/frozen_validation.json').read_text())
    assert audit['status']=='PASS'
    replay=json.loads((RUN/'results/audit/validation.json').read_text())
    geometry=json.loads((RUN/'results/structure/validation.json').read_text())
    align=json.loads((RUN/'results/alignment/validation.json').read_text())
    assert geometry['status']==align['status']=='PASS'
    summary=pd.read_csv(RUN/'results/four_system_summary.csv')
    contact=pd.read_csv(RUN/'results/structure/four_system_contact_summary.csv')
    consensus=pd.read_csv(RUN/'results/structure/MpaD_consensus12_verified.tsv',sep='\t')
    aligned=pd.read_csv(RUN/'results/alignment/alignment_summary.csv')
    cross=pd.read_csv(RUN/'results/alignment/MpaD_consensus12_cross_system.csv')
    null=pd.read_csv(RUN/'results/structure/MpaD_separation_matched_null.csv')
    model_rows='\n'.join(f"| {name} | {d['N']} × {d['L']} | {d['Neff']:.6f} | {d['Neff_over_L']:.8f} | {d['decision']} |"
        for name,d in audit['cohorts'].items())
    four_rows='\n'.join(f'| {r.system} | {r.N} × {r.L} | {r.Neff_over_L:.6f} | {r.eligible_pairs:,} | {r.Spearman_rho:.6f} | {r.Top20_intersection}/{r.Top50_intersection}/{r.Top100_intersection} | {r.optimizer} |' for r in summary.itertuples())
    con_rows='\n'.join(f'| {r.system} | {r.selection} | {r.contacts}/{r.evaluable} | {r.total} |' for r in contact.itertuples() if r.selection in ['MIp_top50','DCA_top50','consensus_top50'])
    pair_rows='\n'.join(f'| {r.aa_i}{r.ref_i}–{r.aa_j}{r.ref_j} | {r.MIp_rank} / {r.DCA_rank} | {r.min_heavy_A:.4f} | {"是" if r.contact_le5A else "否"} | {r.pLDDT_i:.2f} / {r.pLDDT_j:.2f} |' for r in consensus.itertuples())
    align_rows=[]
    for r in aligned.itertuples():
        subset=cross[cross.target==r.target]
        align_rows.append(f'| {r.target} | {r.aligned_length_reported} | {r.TM_score_source_normalized:.5f} / {r.TM_score_target_normalized:.5f} | {r.RMSD_reported_A:.2f} | {subset.target_ref_i.notna().sum()}/12 | {(subset.mapping_status=="both_CA_fit_le3A").sum()}/12 |')
    null_rows='\n'.join(f'| {r.selection} | {r.contacts}/{r.total} | {r.matched_null_expected_contacts:.4f} | {r.enrichment:.2f} |' for r in null.itertuples())
    report=f'''# MpaD 冻结结果整合、独立复核与四体系结构比较

2026-12-08（Asia/Tokyo）。已恢复精确冻结提交 **af3583833e69d57dadb0af2d0d8fa8a385d22a8e**，独立核验完整 MSA/权重与全对分数，并完成四体系统计、MpaD 共识距离和结构叠合。广义真菌 P450 背景可用于探索性分析；**MpaD 证据限定集仍为 HOLD，DCA 收敛也仍未确认**。

## 三套模型分别能回答什么

| 冻结数据集 | N × L（含参考） | Neff | Neff/L | 阶段判定 |
| --- | ---: | ---: | ---: | --- |
{model_rows}

`refseq_default` 是默认双域筛选；`reviewed_union` 汇合 RefSeq、UniProt 及有文献支持的单域对照，排除 AndK；`fungal_p450_background` 允许尚无 MpaD 功能归属证据的单 P450 候选。背景最终包含472条单域、7条融合候选和1条参考。它通过深度门槛不等于这480条均为MpaD或CYP631。

本轮独立重算三个模型的全部邻居数、每行权重、行列覆盖、锚点、投影和去重。共同有效位置≥0.70L、共同位置identity≥0.80时为邻居，每行含自身，Neff=Σ1/邻居数。参考为DAA35181.1（853 aa）；窗口52–501，锚点E364/R367/C449。严格合并集在446列上需Neff≥133.8，现为5.285714，保持HOLD。

原始RefSeq返回500条，已逐条核对accession.version和完整蛋白长度，**达到500条上限**；这是一次截断的候选池，不是完整真菌家族普查。原来本地的等待记录已由已完成冻结结果接续，旧日志仍保留。

## 冻结和复算的完整数值验收

两种方法各覆盖 **95,266** 个唯一模型配对。两端均有氨基酸变异且融合参考间隔≥6的共同池为 **88,080** 对。全部95,266对的21状态加权经验MI、自然对数、非对角APC及MIp均从冻结MSA和外部权重独立重算；与冻结文件的最大差为 MI `{audit['MSA_MI_max_error_vs_rounded_frozen']['raw_MI']:.3g}`、APC `{audit['MSA_MI_max_error_vs_rounded_frozen']['APC']:.3g}`、MIp `{audit['MSA_MI_max_error_vs_rounded_frozen']['MIp']:.3g}`，均符合导出分数的舍入精度。

| 项目 | 12月4日冻结 | 附件中的12月8日复算 |
| --- | ---: | ---: |
| 同池Spearman ρ | 0.6659394224694003 | 0.6658937146458300 |
| Top20 / Top50 / Top100交集 | 5 / 12 / 29 | 5 / 12 / 29 |
| 实际迭代 | 82 | 83 |
| 终止状态 | MINIMUMSTEP | ROUNDING_ERROR |
| DCA正常收敛 | 未确认 | 未确认 |

按全部模型坐标逐对连接，冻结与附件复算的 **MIp最大绝对差=0，CN最大绝对差=5.2×10⁻⁵**。12个Top50共识对的坐标集合全部重现。这里审计了附件的既有DCA复算，没有把同一文件再次分析称为新跑了一次DCA。

DCA均记录同一组外部权重、`-g`、λh=0.01、λe=91.77、单精度OpenMP四线程，上限100；其优化器状态不足以确认正常收敛。很小的分数差和相同共识集合支持这一排序的重复性，不能替代收敛、正则化敏感性或功能验证。工具来源为[plmc固定版本](https://github.com/debbiemarkslab/plmc/tree/18c9e55e3bd2f14f4968be19a807b401996c929a)。

## 十二个共识对的预测结构核验

从冻结包的 **AF-I7LRH3-F1 v6 A链**重新读取853个残基，序列与融合参考逐位一致。使用model 1、occupancy>0的非H/D原子，同名原子按最高occupancy、再按altloc字典序选择；最小重原子距离≤5 Å记接触。独立重算的200条Top100记录均与冻结表一致到其四位小数精度。

| 融合参考残基对 | 冻结MIp / DCA名次 | 最短重原子距离 Å | ≤5 Å | 两端pLDDT |
| --- | ---: | ---: | --- | ---: |
{pair_rows}

**7/12是共识集合中的预测接触；MIp自身Top50是12/50，DCA自身Top50是24/50。** 所有配对均可评估。未接触的五对仍保留为探索性诊断对象，不据此指定其生物学成因。

![十二对共识的距离及局部置信度](results/figures/MpaD_consensus12.png)

局部pLDDT不等于位点间作用或相对取向已获得验证；本轮未取得PAE矩阵，也未分析融合跨域耦合。置信度含义依据[EMBL-EBI说明](https://www.ebi.ac.uk/training/online/courses/alphafold/inputs-and-outputs/evaluating-alphafolds-predicted-structures-using-confidence-scores/plddt-understanding-local-confidence/)。坐标来自[AlphaFold DB I7LRH3](https://alphafold.ebi.ac.uk/entry/I7LRH3)，模型v6，依[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)使用；它是预测坐标，其他三体系使用实验结构。

## 结构富集的序列间隔对照

固定共同池88,080对中有852对预测接触（0.9673%）。对每种选择集合逐一匹配参考序号间隔，在同间隔层内无放回抽样；10,000次，种子20261208。期望接触数按每层精确比例相加，不以模拟平均代替理论期望。

| 固定选择集合 | 实际接触 | 匹配随机期望接触数 | 相对富集 |
| --- | ---: | ---: | ---: |
{null_rows}

三个集合的模拟尾部计数均为0，加一修正后估计为1/10001，不能写作真实p=0。随机区间是对照抽样分布，不是实验准确率的置信区间。这个对照只约束序列间隔，未匹配系统发育、端点度数、残基组成或pLDDT；它不是保留系统发育关系的MSA零模型。

## 四体系冻结基线

| 体系 | N × L | Neff/L | 合格配对 | 同池ρ | Top20/50/100交集 | 冻结DCA状态 |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
{four_rows}

| 体系 | 选择集合 | 接触/可评估 | 原定对数 |
| --- | --- | ---: | ---: |
{con_rows}

这是一张描述性比较表。TamI使用pairwise-delete的MI频率估计，另外三套使用包含gap的21状态；TxtC权重相同率分母为全部模型列，其他三套为共同有效位点且要求共同覆盖≥70%L。候选功能范围、列掩码、深度、正则化和结构来源也不同，因此不能把接触比例直接解释为公平的方法性能排名。TamI缺坐标的配对以不可评估保留，不计作非接触。

![四体系方法交集与结构接触](results/figures/four_system_comparison.png)

完整表 [four_system_summary.csv](results/four_system_summary.csv) 保留这些方法差异；[50对共识长表](results/structure/four_system_consensus_top50.csv)逐行保留参考序列、编号、排名、最近原子和结构类型。

## 结构叠合与跨体系对应

使用[官方US-align](https://zhanggroup.org/US-align/) 20260328版，固定MpaD 52–501的450个Cα，分别与6XA2 A、6F0B A、9VGM A的已观察天然Cα做顺序结构叠合；不包含表达标签、MpaE域或配体。输出矩阵、原始日志和所有映射均保存。矩阵正交性、每条距离输出和三个催化保守锚点均经复核。

| 对照体系 | 工具报告对齐长度 | TM（MpaD长度/目标长度归一化） | RMSD Å | 共识双端可映射 | 双端残差≤3 Å |
| --- | ---: | ---: | ---: | ---: | ---: |
{chr(10).join(align_rows)}

E364/R367/C449依次对应TamI E287/R290/C359、TxtC E272/R275/C344、RosC E283/R286/C354。3 Å只是便于审查的局部拟合描述阈值，不是经过校准的等价概率。Cα导出保留三位小数，RosC原坐标精度更高；距离验证使用实际导出输入，最终映射残差用原始精度重算，最大导出舍入位移0.00078 Å。

![同一MpaD坐标框架中的P450核心叠合](results/figures/P450_structural_overlays.png)

唯一同时落入另一个体系Top50共识的暂定对应为 **MpaD D160–Y470 → TxtC 126–365**。前者名次5/2、预测距离2.6734 Å；后者名次1/1、6F0B距离5.0933 Å。两端Cα残差约2.88/3.31 Å，后一端超过描述阈值，且接触判定靠近5 Å边界。因此这只是可继续核查的结构线索，不认定功能残基保守或相同反应机制，也不赋予突变优先级。

[36行跨体系对应表](results/alignment/MpaD_consensus12_cross_system.csv)保留无法映射、局部残差、目标是否可评分及两方法名次。未进入其他体系共识不能解释为功能不重要。也可在叠合目录用PyMOL打开`view_four_systems.pml`；其展示为Cα轨迹，缺坐标区段不连成主链。

## 导入与复现记录

复算ZIP的19项、结果ZIP的22项及冻结目录90项哈希均已核验。Windows Git导出对81个文件转换了换行；只有其LF恢复结果精确匹配原冻结SHA256时才导入，并保留原始ZIP、Git导出和逐文件传输记录。`.gitattributes`固定该数据包的原始字节，防止后续Git换行转换破坏校验。

冻结目录 [round1_freeze_20261204](../round1_freeze_20261204/README_FINAL.md) 和已完成的 [RefSeq独立快照](../round1_refseq_completed_20261204/README_FINAL.md)已接入项目；本地早期等待记录不再代表当前结果。原始RefSeq记录保留在其原目录。

在WSL的BEEP根目录，使用现有`/home/byep101/venvs/tami_structure/bin/python`运行本目录脚本：

```bash
P=mpade_mpad_project/coevolution/replay_integration_20261208
PY=/home/byep101/venvs/tami_structure/bin/python
"$PY" "$P/scripts/audit_replay.py"
"$PY" "$P/scripts/audit_frozen.py"
"$PY" "$P/scripts/compare_structures.py"
"$PY" "$P/scripts/align_structures.py"
"$PY" "$P/scripts/plot_results.py"
python3 "$P/scripts/verify_results.py"
```

复跑产生的新文件会改变本目录交付清单，应另建诊断目录或重新验收后再冻结；不要覆盖12月4日冻结输入。`audit/validation.json`是最初只有复算包时的分数审计，完整输入复核以`audit/frozen_validation.json`为准。

后续优先按CYP631家族、BGC邻域和已知异途径证据扩充功能范围更明确的同源集，并在新目录重算深度。数值方面另建精度/线搜索诊断，只有通过收敛检查后才解释正则化敏感性；本轮没有把未收敛排序升级为MpaD特异功能或融合界面结论。
'''
    (RUN/'README.md').write_text(report,encoding='utf-8')
    index='''# MpaDE / MpaD 共进化分析

2026-12-08：已导入12月4日冻结结果，并完成复算包验收、完整MSA/权重复核、四体系表和结构叠合。**广义真菌P450背景可用于探索性比较；MpaD证据限定集仍为HOLD，DCA仍未确认收敛。**

'''
    index+='| 数据集 | N × L | Neff | Neff/L | 判定 |\n| --- | ---: | ---: | ---: | --- |\n'+model_rows
    index+='''

广义背景的两方法Top20/50/100交集为5/12/29；12对冻结Top50共识全部在复算中重现。AF v6中有7/12对预测接触；各方法自身Top50分别为MIp 12/50、DCA 24/50。这些分母分别报告。

- [本轮报告、图件、独立验证与复现命令](replay_integration_20261208/README.md)
- [四体系完整统计表](replay_integration_20261208/results/four_system_summary.csv)
- [十二对共识的跨体系结构对应](replay_integration_20261208/results/alignment/MpaD_consensus12_cross_system.csv)
- [12月4日冻结目录](round1_freeze_20261204/README_FINAL.md)
- [已完成RefSeq主批快照](round1_refseq_completed_20261204/README_FINAL.md)

`round1_stage1_01/`保留本地最初的等待历史；它不再代表最新进度。此前UniProt补充批及AndK排除版本也原样保留，见 [默认补充批](supplement_uniprot_20261204/README.md) 和 [AndK审查后补充批](supplement_uniprot_reviewed_20261204/README.md)。不要把8×446的旧补充集、8×445的RefSeq默认集、14×446的证据合并集与480×437的背景集混为一套模型。

融合参考DAA35181.1为853 aa，比较窗口52–501，锚点E364/R367/C449。所有MpaD评分坐标使用融合参考编号；437个模型列另行映射。没有对MpaE或P450–水解酶跨域耦合评分。

下一阶段是以CYP631家族和BGC证据补充独立同源，以及单独检查DCA数值终止。两个文献单域对照见 [CYP631说明](../literature_notes/known_CYP631_controls_20261204/README.md)。
'''
    (BASE/'README.md').write_text(index,encoding='utf-8')
    old=BASE/'round1_stage1_01'
    status=json.loads((old/'execution_status.json').read_text())
    if not (old/'execution_status_at_20261204.json').exists():
        (old/'execution_status_at_20261204.json').write_text(json.dumps(status,indent=2)+'\n')
    status.update(status='RESULTS_RECOVERED_FROM_FROZEN_COMMIT',recovered_date_JST='2026-12-08',
                  recovered_commit='af3583833e69d57dadb0af2d0d8fa8a385d22a8e',
                  completed_snapshot='../round1_refseq_completed_20261204',
                  note='Original local waiting logs retained; completed result verified from supplied bundle, not a new BLAST submission')
    (old/'execution_status.json').write_text(json.dumps(status,indent=2)+'\n')
    readme=old/'README.md';text=readme.read_text(encoding='utf-8')
    notice='> 2026-12-08更新：该RID的完成结果已从冻结提交恢复并独立核验。最新入口为[已完成RefSeq快照](../round1_refseq_completed_20261204/README_FINAL.md)和[整合报告](../replay_integration_20261208/README.md)。以下文字记录的是此前的本地等待历史。\n\n'
    if not text.startswith('> 2026-12-08更新：'):readme.write_text(notice+text,encoding='utf-8')
    software={p:importlib.metadata.version(p) for p in ['numpy','pandas','scipy','biopython','matplotlib']}
    (RUN/'results/software.json').write_text(json.dumps(software,indent=2)+'\n')
    (RUN/'results/completion.json').write_text(json.dumps(dict(status='COMPLETE_PENDING_FINAL_HASH_CHECK',
        date_JST='2026-12-08',MIp_all_pairs_independently_recomputed=95266,DCA_newly_optimized_in_this_integration=False,
        DCA_supplied_frozen_and_replay_scores_fully_audited=True,MIp_DCA_reviewed_union=False,
        functional_specificity_status='HOLD',optimizer_converged=False),indent=2)+'\n')
    print('Integrated report and project index written')


if __name__=='__main__':main()
