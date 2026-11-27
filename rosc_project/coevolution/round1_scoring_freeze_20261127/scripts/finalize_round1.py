#!/usr/bin/env python3
"""Finalize the observed valid run once, then write an exhaustive immutable inventory."""
import csv
import json
from pathlib import Path
import re
import shutil
import subprocess
import sys
from datetime import datetime,timezone
from run_scoring import sha

RUN=Path(__file__).resolve().parents[1]

def main():
    if (RUN/'frozen_sha256.tsv').exists():raise SystemExit('Already frozen; use read-only validator')
    manifest=RUN/'run_manifest.json';m=json.loads(manifest.read_text())
    provenance=RUN/'logs/plmc_source';provenance.mkdir(exist_ok=True)
    base=Path('/home/byep101/software/plmc')
    for rel in ['src/plm.c','src/weights.c','scripts/read_params.m']:
        source=base/rel;target=provenance/source.name;shutil.copy2(source,target)
        m['sources'].append(dict(source=str(source),copy=str(target.relative_to(RUN)),sha256=sha(source),bytes=source.stat().st_size))
    version=subprocess.run(['git','-C',str(base),'rev-parse','HEAD'],stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True)
    m['plmc']['source_commit']=version.stdout.strip() if version.returncode==0 else 'not available'
    m['plmc']['actual_iterations']=max(int(x) for x in re.findall(r'^(\d+)\t',(RUN/'logs/plmc_100.log').read_text(),flags=re.M))
    m['plmc']['binary_header_semantics']={'weight_array':'inverse input weights at default scale 1','iteration_field':'configured maximum 100; actual iterations 77 from log','modeled_states':20,'gap_mode':'-g excludes gaps from potential calculations'}
    m['plmc']['retry_200_status']='NOT_TRIGGERED: optimizer status ROUNDING_ERROR, not MAXIMUMITERATION'
    m['method_sources']=[{'url':'https://github.com/debbiemarkslab/plmc','accessed_date_JST':'2026-11-27',
                         'supports':'external weights, focus/gap parameters and column 6 APC-corrected Frobenius CN'},
                        {'local':'logs/plmc_source/plm.c','supports':'actual binary writer stores inverse weights and configured iteration cap'}]
    structure_paths=list((RUN/'results/structure').glob('*'))+list((RUN/'results/figures').glob('*'))+[RUN/'results/compare/fixed_site_review.csv']
    # This step was already observed via exec_command, with process exit 0.
    m['steps']['structure']={'argv':['python3',str(RUN/'scripts/analyze_structure.py')],
      'execution_evidence':'Observed exec_command result: exit 0, elapsed 9.5270122 seconds; performed before final validation',
      'exit_code':0,'input_hashes':{str(p.relative_to(RUN)):sha(p) for p in [RUN/'scripts/analyze_structure.py',RUN/'input/source/9VGM.cif',RUN/'results/compare/mip_ranked.csv',RUN/'results/compare/dca_ranked.csv']},
      'output_hashes':{str(p.relative_to(RUN)):sha(p) for p in structure_paths}}
    m['structure_status']='COMPLETE';m['figure_visual_review']='All three PNGs inspected at native resolution; labels and legends readable; no clipping'
    table1=[['input_N',250],['input_L',396],['masked_reference_positions',92],['masked_source_columns',83],['duplicates_removed',0],['coverage_removals',0],
      ['final_N',250],['final_L',313],['Neff',m['model']['Neff']],['Neff_per_L',m['model']['Neff_per_L']],['optimizer_status','ROUNDING_ERROR'],['optimizer_converged',False],['actual_iterations',77],['iteration_cap',100],['lambda_h',0.01],['lambda_e',65.73],['threads',4]]
    with (RUN/'results/input_optimizer_summary.csv').open('w',newline='') as f:
        writer=csv.writer(f);writer.writerow(['metric','value']);writer.writerows(table1)
    (RUN/'review/deferred_tasks.md').write_text('''# 第二轮待处理事项

现有评分仅适用于 RosC 参照检索得到的近缘 P450 候选池，其中包括 TylI 相似成员。RosC 特异功能解释继续 HOLD。

- 比较 KC207、ACA25 和其余优先候选的完整 BGC、产物、基因顺序和实验功能参照；249 条候选的已有标签见 input/source/candidate_evidence_all249.tsv。
- 正式 IQ-TREE 的状态单独追踪于第二阶段目录；本轮只保存其执行状态快照，不等待、重启或改动旧任务。
- 重建 FG loop 的可靠同源对应，重点检查 L176。当前标记 excluded_alignment_uncertainty，不补入本轮评分。
- 若需要评估优化器或正则化敏感性，在 v2 新建运行；0.5×/2×lambda_e 均 deferred。不得按期望位点名次挑选结果。
- 扩展多结构、配体距离及网络分析；本轮仅 9VGM 链 A 的分子内接触描述。

本轮数值核验不证明同功能家族或因果机制。较高结构接触率与方法相关性也不构成功能验证。
''',encoding='utf-8')
    (RUN/'review/parameter_format_note.md').write_text('''# plmc 参数格式核验说明

最终独立核验增加了二进制内容检查。初次适配依据 read_params.m 的变量名将字段 12 当作原始权重，因此检查失败；核对本地 src/plm.c 的 OutputParametersFull 后确认，实际写入的是 1/(weight × scale)，默认 scale=1。字段 5 保存配置的迭代上限 100，并非真实迭代数；真实日志结束于第 77 次。

已按写出函数修正核验并保留源文件与哈希，外部权重、二进制中的逆权重和 Neff 一致。该修正只影响核验适配；MIp、DCA、排名及结构计算未重跑。read_params.m 和写出函数均存于 logs/plmc_source/。
''',encoding='utf-8')
    manifest.write_text(json.dumps(m,indent=2,ensure_ascii=False)+'\n')
    args=[sys.executable,str(RUN/'scripts/validate_rosc_round1.py'),'--write']
    started=datetime.now(timezone.utc).isoformat()
    with (RUN/'logs/final_validation.log').open('w') as log:
        completed=subprocess.run(args,stdout=log,stderr=subprocess.STDOUT)
    if completed.returncode:raise SystemExit('Final validation failed; inspect logs/final_validation.log')
    v=json.loads((RUN/'validation.json').read_text());assert v['status']=='PASS'
    m['steps']['final_validation']=dict(argv=args,started_utc=started,finished_utc=datetime.now(timezone.utc).isoformat(),exit_code=completed.returncode,
      input_hashes={'scripts/validate_rosc_round1.py':sha(RUN/'scripts/validate_rosc_round1.py')},
      output_hashes={p:sha(RUN/p) for p in ['validation.json','logs/final_validation.log']})
    m.update(freeze_status='FROZEN_EXPLORATORY',score_status='COMPLETE_VALIDATED',optimizer_status=m['plmc']['optimizer_status'],
      optimizer_converged=False,optimization_review_required=True,finished_utc=datetime.now(timezone.utc).isoformat(),
      comparison={'eligible_pairs':v['eligible_pairs'],'spearman_rho':v['spearman_rho'],'top_overlap':v['top_overlap']},
      validation_check_count=v['check_count'],structure_contacts=v['structure_contacts'])
    p=RUN/'results/dca/plmc.params'
    m['large_local_artifacts']=[dict(path=str(p),windows_path='C:/Users/31441/Desktop/work/BEEP/rosc_project/coevolution/round1_scoring_freeze_20261127/results/dca/plmc.params',bytes=p.stat().st_size,sha256=sha(p),git_status='excluded by repository .gitignore; local artifact only; no remote upload performed')]
    m['reproduction']={'score_driver':'python3 scripts/run_scoring.py (before freezing; requires existing local plmc)',
      'structure':'python3 scripts/analyze_structure.py (before freezing)',
      'verify_frozen':'python3 scripts/validate_rosc_round1.py (read-only; validates frozen SHA256 inventory)',
      'new_version':'copy sources/scripts into a new run directory; preserve v1 and adjust explicit source/run paths',
      'frozen_inventory_excludes':['frozen_sha256.tsv itself','Python __pycache__ runtime cache']}
    readme='''# RosC 第一轮探索性共进化结果

2026-11-27（Asia/Tokyo）。**已完成稳定核心 MIp/APC、plmc DCA、同集合比较和野生型结构基础映射，并经独立核验冻结。** 范围为 RosC 参照检索得到的现有近缘 P450 候选池，包含 TylI 相似成员；RosC 特异功能结论仍为 HOLD。

| 输入与优化器 | 实测结果 |
| --- | --- |
| 原诊断投影 → 最终模型 | 250 × 396 → 250 × 313 |
| 不稳定参考位置 / 移除的已有模型列 | 92 / 83 |
| 投影重复 / 行列覆盖新增移除 | 0 / 0 |
| Neff / Neff每列 | 118.608896 / 0.378942 |
| 每方法完整位点对 / 共同比较对 | 48,828 / 42,938 |
| DCA参数 | 外部权重；lambda_h=0.01；lambda_e=65.73；4线程；-f、-g；上限100次 |
| 实际优化器状态 | ROUNDING_ERROR，第77次停止；退出码0，未确认收敛 |
| Top20 / 50 / 100 方法交集 | 7 / 16 / 32 对 |
| 同集合 Spearman相关 | 0.732965 |
| 9VGM A链 Top20 接触 | MIp 7/20；DCA 15/20；双方均20/20可评价 |
| 9VGM A链 Top50 接触 | MIp 11/50；DCA 22/50；双方均50/50可评价 |

权重要求共同非gap覆盖≥0.7L，且共同覆盖内相同率≥0.8，包含自身。MIp 采用21状态经验频率、无伪计数、自然对数及全非对角APC。DCA 的 CN 已由 plmc 做APC，不再重复校正；-g 下势函数使用20个氨基酸状态。比较要求双方使用相同可变位点对及参考间隔≥6；gap不作为判断氨基酸可变性的替代。结构按≤5 Å最小重原子距离记接触，分母为可评价对。

9VGM 的实体1、链A中，实体位置5–388与RosC参考22–405的384个残基完全一致，且全部具有坐标。参考1–21未包含在构建体中；实体额外前缀GSHM不强行对应。完整编号、插入码与坐标状态见 [结构映射](results/structure/9VGM_A_reference_mapping.csv)。

| 检查位点 | 模型状态 | MIp最佳pair名次（伙伴） | DCA最佳pair名次（伙伴） |
| --- | --- | --- | --- |
| P107 | 保留、可变 | 978（191） | 118（151） |
| L176 | excluded_alignment_uncertainty | NA | NA |
| S248 | 保留、可变 | 337（298） | 302（163） |
| S254 | 保留、可变 | 467（243） | 32（281） |
| V277 | 保留、可变 | 30（369） | 4（369） |
| E283 | 保留、不变 | NA | NA |
| R286 | 保留、不变 | NA | NA |
| I319 | 保留、可变 | 297（309） | 163（405） |
| C354 | 保留、不变 | NA | NA |

九个位点均有可靠结构坐标。不变位点无合格共变排名，不能据此判断为不重要。V277–369 是后续可核查的高分联系，当前不作因果或突变优先级结论。L176的屏蔽依据见 [原对齐敏感性表](input/source/site_mapping_sensitivity.tsv)。

三张图：[Top20对照](results/figures/figure1_top20_comparison.png)、[同集合分数关系](results/figures/figure2_score_relationship.png)、[结构接触](results/figures/figure3_structure_contacts.png)；同时保存SVG。完整表格见 [九位点状态表](results/compare/fixed_site_review.csv)、[输入与优化器表](results/input_optimizer_summary.csv)、[全排名](results/compare/ranked_comparison.csv)。

核验入口：[validation.json](validation.json)、[run_manifest.json](run_manifest.json)、[冻结清单](frozen_sha256.tsv)。只读复核命令：从本目录运行 `python3 scripts/validate_rosc_round1.py`。4项预处理边界测试通过；最终核验独立复算权重、完整pair集合、有限值、参考字母、二进制模型、排名和全部Top50结构距离。状态为 `FROZEN_EXPLORATORY` / `COMPLETE_VALIDATED`，同时保留 `optimizer_converged=false` 与 `optimization_review_required=true`。

局限：稳定仅表示已测试对齐之间对应一致；候选池的功能范围未确认；优化器未确认收敛；接触分析限于单一结构链。200次补跑未触发（非MAXIMUMITERATION），正则化敏感性未运行。后续工作见 [第二轮清单](review/deferred_tasks.md)。本轮不修改已完成的第一、二阶段输入和结果。

156,302,305字节的 `results/dca/plmc.params` 仅保存在本机，已列入哈希清单并由Git忽略；未上传远端。脚本及源文件哈希、真实命令、返回码与软件版本均在manifest。plmc参数与CN含义依据[官方说明](https://github.com/debbiemarkslab/plmc)，二进制字段核对见 [格式说明](review/parameter_format_note.md)。
'''
    (RUN/'README_FINAL.md').write_text(readme,encoding='utf-8')
    m['output_hashes']={str(p.relative_to(RUN)):sha(p) for folder in ['input','results','scripts','review','logs'] for p in (RUN/folder).rglob('*') if p.is_file() and '__pycache__' not in p.parts}
    m['output_hashes'].update({p:sha(RUN/p) for p in ['validation.json','README_FINAL.md']})
    manifest.write_text(json.dumps(m,indent=2,ensure_ascii=False)+'\n')
    with (RUN/'frozen_sha256.tsv').open('w',newline='') as f:
        writer=csv.writer(f,delimiter='\t');writer.writerow(['path','bytes','sha256'])
        for p in sorted(RUN.rglob('*')):
            if p.is_file() and p.name!='frozen_sha256.tsv' and '__pycache__' not in p.parts:
                writer.writerow([str(p.relative_to(RUN)),p.stat().st_size,sha(p)])
    print(json.dumps({'freeze_status':m['freeze_status'],'score_status':m['score_status'],'checks':v['check_count'],'optimizer':m['plmc']['optimizer_status']},indent=2))

if __name__=='__main__':main()
