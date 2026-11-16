"""Freeze an already validated RosC stage-one run and create a compact audit bundle."""
from pathlib import Path
import argparse
import csv
import datetime as dt
import hashlib
import json
import zipfile


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def save(path, obj):
    path.write_text(json.dumps(obj, indent=2, ensure_ascii=False) + '\n', encoding='utf-8')


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--run', type=Path, required=True)
    a = p.parse_args()
    run = a.run.resolve()
    project = Path(__file__).resolve().parents[2]
    if (run / 'frozen_sha256.tsv').exists():
        raise FileExistsError('Already frozen; do not overwrite this run')
    summary = json.loads((run / '05_qc/Neff_QC_summary.json').read_text())
    validation = json.loads((run / '05_qc/independent_validation.json').read_text())
    screen = json.loads((run / '02_intake/screen/screen_summary.json').read_text())
    execution = json.loads((run / 'execution_status.json').read_text())
    searchdir = run / '01_search/batch01_clusterednr_actinomycetota'
    search = json.loads((searchdir / 'search_record.json').read_text())
    assert validation['status'] == 'PASS' and search['status'] == 'COMPLETE'
    assert all(c['returncode'] == 0 for c in execution['commands'])
    frozen_at = dt.datetime.now(dt.timezone.utc).isoformat()
    execution.update(status='COMPLETE_VALIDATED', finalized_utc=frozen_at,
                     independent_validation='05_qc/independent_validation.json',
                     biological_decision='HOLD', MIp_DCA_run=False)
    save(run / 'execution_status.json', execution)
    decision = dict(stage1_status='COMPLETE_VALIDATED', depth_decision='PLANNING_TARGET_MET',
                    biological_interpretation='HOLD', MI_DCA='NOT_RUN',
                    N=summary['N'], L=summary['L'], Neff=summary['Neff'], Neff_over_L=summary['Neff_over_L'],
                    planning_threshold=.30, threshold_is_not_DCA_validity_guarantee=True,
                    blockers=['RosC orthology/function not established', 'Phylogenetic/paralog grouping pending',
                              'Candidate BGC neighborhood pending', 'FG-loop alignment stability pending'],
                    L176=dict(occupancy=.604, model_status='filtered_low_occupancy',
                              full_MSA_retained=True, threshold_unchanged=.70),
                    next_run_policy='New run ID for new inputs, curated family set or method changes')
    save(run / '05_qc/decision.json', decision)
    collection = []
    for path in sorted(searchdir.iterdir()):
        if path.suffix not in ('.fasta', '.csv', '.xml', '.html', '.txt'):
            continue
        efetch = path.name.startswith('complete_batch_')
        collection.append(dict(file=str(path.relative_to(run)), byte_size=path.stat().st_size,
                               sha256=sha(path), collection_date='2026-11-16',
                               source_url=('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi'
                                           if efetch else 'https://blast.ncbi.nlm.nih.gov/Blast.cgi'),
                               RID=search['RID'],
                               note=('Derived concatenation of untouched EFetch batches' if path.name == 'RosC_batch01_complete.fasta'
                                     else 'Raw server response'),
                               validation_status='PASS; see search_record/full_sequence_validation/independent_validation'))
    with (run / '05_qc/data_collection_log.tsv').open('w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=list(collection[0]), delimiter='\t')
        w.writeheader()
        w.writerows(collection)
    source_paths = sorted((project / 'coevolution/scripts').glob('*.py'))
    kit = project / 'coevolution/toolkit_v1/RosC_Stage1_Toolkit'
    source_paths += sorted(p for p in kit.rglob('*') if p.is_file() and '__pycache__' not in p.parts)
    manifest = dict(run_id=run.name, finalized_utc=frozen_at, client_date='2026-11-16', timezone='Asia/Tokyo',
                    scope='Homolog, dual-reference QC, MSA, Neff only', decision=decision,
                    reference_validation='00_reference/reference_validation.json',
                    search_record=str((searchdir / 'search_record.json').relative_to(run)),
                    search_RID=search['RID'], screen_settings=screen['settings'],
                    prepare_settings=dict(coverage_min=.7, occupancy_min=.7, theta=.8, shared_fraction_min=.7,
                                          anchors={'283': 'E', '286': 'R', '354': 'C'}, self_included=True,
                                          exact_dedup_after_projection=True, max_naive_N=1500),
                    methods_deviations=['NCBI URL API and EFetch used instead of manual web export',
                                        'WSL computation on existing Windows-mounted repository, not a Linux-filesystem checkout'],
                    toolkit_modified=False, all_existing_raw_inputs_unchanged=True,
                    source_code_hashes={str(p.relative_to(project)): sha(p) for p in source_paths},
                    source_archive_hashes={p.name: sha(p) for p in (run / '00_reference').iterdir()
                                           if p.suffix in ('.zip', '.docx')},
                    authoritative_outputs=summary['hashes'],
                    validation_file='05_qc/independent_validation.json',
                    hashes_file='frozen_sha256.tsv', audit_bundle='RosC_stage1_review_bundle.zip')
    save(run / 'run_manifest.json', manifest)
    files = sorted(p for p in run.rglob('*') if p.is_file() and '__pycache__' not in p.parts)
    with (run / 'frozen_sha256.tsv').open('x', encoding='utf-8', newline='') as f:
        w = csv.writer(f, delimiter='\t')
        w.writerow(['relative_path', 'byte_size', 'sha256'])
        for path in files:
            w.writerow([path.relative_to(run).as_posix(), path.stat().st_size, sha(path)])
    # The review bundle includes analysis and audit outputs; raw downloads stay in the run.
    selected = [run / p for p in ['README.md', 'run_manifest.json', 'execution_status.json', 'frozen_sha256.tsv',
                                 '00_reference/reference_validation.json',
                                 '02_intake/candidate_index.tsv', '02_intake/normalize_summary.json',
                                 '02_intake/rosc_ref.faa', '02_intake/rosd_ref.faa',
                                 '02_intake/screen/screen_summary.json', '02_intake/screen/screen_audit.tsv',
                                 '03_msa/RosC_full_MSA.faa', '03_msa/mafft.log']]
    selected += sorted(p for p in (run / '04_prepare').iterdir() if p.is_file())
    selected += sorted(p for p in (run / '05_qc').iterdir() if p.is_file())
    archive = run / 'RosC_stage1_review_bundle.zip'
    with zipfile.ZipFile(archive, 'x', compression=zipfile.ZIP_DEFLATED) as z:
        for path in selected:
            z.write(path, path.relative_to(run).as_posix())
    with zipfile.ZipFile(archive) as z:
        assert z.testzip() is None
        for path in selected:
            assert hashlib.sha256(z.read(path.relative_to(run).as_posix())).hexdigest() == sha(path)
    with (run / 'frozen_sha256.tsv').open() as f:
        for row in csv.DictReader(f, delimiter='\t'):
            assert sha(run / row['relative_path']) == row['sha256'], row['relative_path']
    print(json.dumps(dict(status='FROZEN_AND_BUNDLE_VERIFIED', frozen_files=len(files),
                           review_bundle_files=len(selected), archive_bytes=archive.stat().st_size,
                           archive_sha256=sha(archive), decision=decision), indent=2))


if __name__ == '__main__':
    main()
