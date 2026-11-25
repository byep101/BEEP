"""Finalize only after the formal tree succeeds, then package the evidence."""
from pathlib import Path
import csv, datetime as dt, hashlib, json, re, shutil, subprocess, sys, zipfile
import numpy, Bio

ROOT = Path(__file__).resolve().parents[3]
COEV = ROOT / 'rosc_project/coevolution'
RUN = COEV / 'round2_alignment_phylogeny_20261124'
SCRIPTS = COEV / 'scripts'


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def load(p):
    return json.loads(p.read_text())


def dump(p, obj):
    p.write_text(json.dumps(obj, indent=2, ensure_ascii=False) + '\n', encoding='utf-8')


def main():
    execution = load(RUN / 'phylogeny/execution.json')
    assert execution.get('returncode') == 0, 'Do not finalize while the formal tree is pending or failed'
    assert subprocess.run(['pgrep', '-x', 'iqtree2'], stdout=subprocess.DEVNULL).returncode == 1
    for script in ['analyze_stage2_tree.py', 'validate_stage2_run.py']:
        with (RUN / 'logs' / (script.removesuffix('.py') + '.log')).open('w') as log:
            subprocess.run([sys.executable, str(SCRIPTS / script)], stdout=log, stderr=subprocess.STDOUT, check=True)
    assert load(RUN / 'validation/validation_summary.json')['status'] == 'PASS'
    summary = load(RUN / 'tree_review/summary.json')
    minimum = summary['smallest_split_containing_all_context_priority_and_reference']
    comparison = summary['same_alignment_FastTree_comparison']
    bootstrap = '; '.join(summary['bootstrap_stop_messages']) or 'See original log for stopping details'
    convergence = summary['UFBoot_correlation_threshold_0_99_met']
    convergence_note = ('末次相关系数达到 0.99 停止标准。' if convergence else
        '末次相关系数未达到 0.99，支持度需进一步检查。' if convergence is False else
        '未从日志解析到相关系数，需直接查看原始停止信息。')
    block = f'''正式 **IQ-TREE 2.4.0 已完成并通过输出核验**，输入为 251 × 395；ModelFinder 按 BIC 选择 **{summary['selected_model_BIC']}**。运行包含 1,000 次 UFBoot 与 1,000 次 SH-aLRT，随机种子 20261118。所有 251 个叶节点 ID 与输入完全一致，枝长有限且非负，`iqtree/log/treefile/contree` 均已保存。

包含全部 9 条邻域优先候选与 RosC 参考、排除 RosD 的最小无根分裂一侧有 **{minimum['size']}** 个成员，该枝 SH-aLRT/UFBoot 支持度为 **{minimum['raw_support']}**。L176 对应稳定的 24 条序列是否构成独立分裂：**{'是' if summary['L176_stable24_is_unrooted_split'] else '否'}**。同输入 FastTree 与 IQ-TREE 共有 **{comparison['shared_splits']}** 个非平凡分裂，RF={comparison['RF']}，标准化 RF={comparison['normalized_RF']:.6f}；这反映算法/模型敏感性，不是生物学重复。

UFBoot 停止信息（原日志）：`{bootstrap}`。{convergence_note} 支持度按无根分裂解释，不代表功能认证。此正式树仅包括 RosC/RosD 两个命名参考；TylI 另见下方 252 条探索树，尚未进行包含更多功能参考的正式模型选择树。

2026-11-24 的运行在模型选择过程中中断；2026-11-25 核对进程、输入与二进制哈希后，以完全相同的命令复用模型缓存继续。初次日志和缓存保留于 `phylogeny/attempt1_snapshot.*`。正式命令为 `-m MFP -B 1000 -alrt 1000 -T AUTO -ntmax 4 -seed 20261118`。

结果：[正式树审核摘要](tree_review/summary.json)、[无根分裂及支持度](tree_review/RosC_unrooted_neighborhoods.tsv)、[最大似然树](phylogeny/RosC_RosD_IQTREE.treefile)、[共识树](phylogeny/RosC_RosD_IQTREE.contree)、[IQ-TREE 完整报告](phylogeny/RosC_RosD_IQTREE.iqtree)。'''
    report = RUN / 'README.md'
    content = report.read_text(encoding='utf-8')
    content = re.sub(r'<!-- FORMAL_TREE_STATUS_START -->.*?<!-- FORMAL_TREE_STATUS_END -->',
                     lambda m: '<!-- FORMAL_TREE_STATUS_START -->\n' + block + '\n<!-- FORMAL_TREE_STATUS_END -->', content, flags=re.S)
    content = content.replace('正式 IQ-TREE 当前仍在计算；本报告的树章节将以最终输出更新。', '正式 IQ-TREE 已完成；本轮计算与数据核验通过，生物学解释保持 HOLD。')
    report.write_text(content, encoding='utf-8')
    # Check every local report link before packaging.
    links = re.findall(r'\]\(([^)]+)\)', content)
    for link in links:
        if not link.startswith(('http://', 'https://', '#')):
            assert (RUN / link.split('#')[0]).exists(), 'Broken report link: ' + link
    scripts = sorted(p for p in SCRIPTS.glob('*stage2*.py') if p.is_file())
    snapshot = RUN / 'provenance/scripts'
    snapshot.mkdir(exist_ok=True)
    for p in scripts:
        shutil.copy2(p, snapshot / p.name)
    dump(RUN / 'provenance/script_inventory.json', [dict(file=str(p.relative_to(ROOT)), sha256=sha(p)) for p in scripts])
    dump(RUN / 'provenance/runtime_versions.json', dict(python=sys.version, numpy=numpy.__version__, biopython=Bio.__version__,
        MAFFT='7.490', BLASTP='2.12.0+', FastTree='2.2.0', IQTREE='2.4.0'))
    dump(RUN / 'stage2_status.json', dict(run_id=RUN.name, finalized_utc=dt.datetime.now(dt.timezone.utc).isoformat(),
        status='COMPUTATIONAL_REVIEW_COMPLETE', validation='PASS', formal_tree='COMPLETE',
        functional_family='NOT_CERTIFIED', biological_gate='HOLD', MIp_DCA_status='NOT_RUN',
        frozen_stage1_changed=False, report='README.md',
        note='Completion refers to this alignment/context/phylogeny review, not the whole coevolution research program'))
    initial_alignment = RUN / 'provenance/alignment_execution_snapshot.json'
    if not initial_alignment.exists():
        shutil.copy2(RUN / 'execution_status.json', initial_alignment)
    aggregate = load(initial_alignment)
    aggregate.update(alignment_finished_utc=aggregate['finished_utc'],
        finished_utc=dt.datetime.now(dt.timezone.utc).isoformat(), status='COMPUTATIONAL_REVIEW_COMPLETE',
        formal_tree_finished_utc=execution['finished_utc'], formal_tree_status='COMPLETE',
        scope='Stage 2 alignment/context/phylogeny review; functional family remains uncertified')
    dump(RUN / 'execution_status.json', aggregate)
    excluded = {'__pycache__', 'matplotlib_cache'}
    # The completion worker and its console remain live during packaging.
    files = sorted(p for p in RUN.rglob('*') if p.is_file() and not excluded.intersection(p.parts)
        and p.name not in {'SHA256SUMS.tsv', 'completion_worker.json', 'completion_worker.log'})
    with (RUN / 'SHA256SUMS.tsv').open('w', newline='') as f:
        w = csv.writer(f, delimiter='\t')
        w.writerow(['file', 'sha256'])
        w.writerows((str(p.relative_to(RUN)), sha(p)) for p in files)
    reports = ROOT / 'rosc_project/reports'
    reports.mkdir(exist_ok=True)
    archive = reports / 'RosC_stage2_progress_bundle_20261125.zip'
    assert not archive.exists(), 'Archive already exists; inspect rather than overwrite'
    included = set(files + [RUN / 'SHA256SUMS.tsv'] + scripts + [COEV / 'README.md'])
    for directory in [COEV / 'round1_homolog_neff_20261116', COEV / 'toolkit_stage2_20261118', COEV / 'toolkit_v1']:
        included.update(p for p in directory.rglob('*') if p.is_file() and not excluded.intersection(p.parts))
    included.update([ROOT / 'rosc_project/data/raw/ncbi/AB740326.1_RosC_RosD_Micromonospora_rosaria_IFO13697.gb',
                     ROOT / 'rosc_project/data/raw/mibig/BGC0002086.3_annotations.json'])
    with zipfile.ZipFile(archive, 'x', compression=zipfile.ZIP_DEFLATED, compresslevel=6) as z:
        for p in sorted(included):
            z.write(p, str(p.relative_to(ROOT)))
    with zipfile.ZipFile(archive) as z:
        assert z.testzip() is None
        assert len(z.namelist()) == len(included)
    manifest = dict(file=archive.name, sha256=sha(archive), bytes=archive.stat().st_size,
        entries=len(included), CRC_check='PASS', created_utc=dt.datetime.now(dt.timezone.utc).isoformat(),
        entrypoint='rosc_project/coevolution/round2_alignment_phylogeny_20261124/README.md')
    dump(reports / 'RosC_stage2_progress_bundle_20261125.manifest.json', manifest)
    print(json.dumps(manifest, indent=2))


if __name__ == '__main__':
    main()
