"""Execute the supplied Stage 2 alignment protocol without changing frozen inputs."""
from pathlib import Path
import csv
import datetime as dt
import hashlib
import json
import os
import platform
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[3]
KIT = ROOT / 'rosc_project/coevolution/toolkit_stage2_20261118/RosC_stage2_package'
RUN = ROOT / 'rosc_project/coevolution/round2_alignment_phylogeny_20261124'
BASE = ROOT / 'rosc_project/coevolution/round1_homolog_neff_20261116'


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def stamp():
    return dt.datetime.now(dt.timezone.utc).isoformat()


def main():
    # An initial integrity check stopped before computation because three local
    # TSVs use CRLF. Permit only this pre-computation directory to be resumed.
    if (RUN/'execution_status.json').exists():
        raise FileExistsError('Execution already started; inspect status before rerun')
    RUN.mkdir(exist_ok=True)
    (RUN / 'logs').mkdir(exist_ok=True)
    (RUN / 'provenance').mkdir(exist_ok=True)
    os.environ['MPLCONFIGDIR'] = str(RUN / 'logs/matplotlib_cache')
    manifest = dict(run_id=RUN.name, started_utc=stamp(), timezone='Asia/Tokyo',
                    status='RUNNING', python=sys.version, platform=platform.platform(),
                    script_sha256=sha(__file__), commands=[], MIp_DCA_run=False,
                    biological_gate='HOLD', frozen_stage1_changed=False)
    def save():
        (RUN / 'execution_status.json').write_text(json.dumps(manifest, indent=2)+'\n')
    def execute(name, argv, stdout=None, cwd=ROOT):
        log = RUN / 'logs' / (name+'.log')
        entry = dict(stage=name, argv=list(map(str, argv)), cwd=str(cwd), started_utc=stamp(), log=str(log.relative_to(RUN)))
        manifest['commands'].append(entry)
        save()
        print('START', name, flush=True)
        with log.open('x') as err:
            if stdout:
                with Path(stdout).open('x') as out:
                    result = subprocess.run(argv, cwd=cwd, stdout=out, stderr=err)
            else:
                result = subprocess.run(argv, cwd=cwd, stdout=err, stderr=subprocess.STDOUT)
        entry.update(returncode=result.returncode, finished_utc=stamp())
        save()
        if result.returncode:
            manifest.update(status='FAILED', failed_stage=name)
            save()
            raise RuntimeError(f'{name} failed: {log}')
        print('DONE', name, flush=True)
    checks=[]
    for row in csv.DictReader((KIT / 'PACKAGE_SHA256SUMS.tsv').open(), delimiter='\t'):
        actual=sha(KIT/row['file'])
        checks.append(dict(file=row['file'], expected=row['sha256'], actual=actual, match=actual==row['sha256']))
    assert checks and all(x['match'] for x in checks)
    comparisons=[]
    for p in sorted((KIT/'source').rglob('*')):
        if p.is_file():
            rel=p.relative_to(KIT/'source'); local=ROOT/rel
            exact=local.exists() and sha(p)==sha(local)
            normalized=local.exists() and p.read_bytes().replace(b'\r\n',b'\n')==local.read_bytes().replace(b'\r\n',b'\n')
            comparisons.append(dict(file=str(rel), package_sha256=sha(p), local_sha256=sha(local) if local.exists() else None,
                                    match=exact, line_endings_only=normalized and not exact, content_match=normalized))
    assert all(x['content_match'] for x in comparisons)
    baseline={str(p.relative_to(BASE)):sha(p) for p in BASE.rglob('*') if p.is_file()}
    (RUN/'provenance/input_integrity.json').write_text(json.dumps(dict(package=checks, local_source=comparisons, frozen_stage1=baseline),indent=2)+'\n')
    execute('supplied_tests',[sys.executable,'-m','unittest','test_stage2.py','-v'],cwd=KIT)
    execute('prepare_inputs',[sys.executable,str(KIT/'prepare_followup.py'),'inputs','--source-root',str(KIT/'source'),'--out',str(RUN/'inputs')])
    execute('mafft_version',['mafft','--version'])
    execute('mafft_same250',['mafft','--localpair','--maxiterate','1000','--thread','4',str(RUN/'inputs/same250.faa')], RUN/'same250_LINSI.faa')
    execute('alignment_review',[sys.executable,str(KIT/'alignment_review.py'),'--baseline',str(BASE/'03_msa/RosC_full_MSA.faa'),'--alternative',str(RUN/'same250_LINSI.faa'),'--out',str(RUN/'alignment_review')])
    execute('mafft_with_RosD',['mafft','--localpair','--maxiterate','1000','--thread','4',str(RUN/'inputs/with_RosD_251.faa')],RUN/'with_RosD_LINSI.faa')
    execute('tree_mask',[sys.executable,str(KIT/'prepare_followup.py'),'tree-mask','--msa',str(RUN/'with_RosD_LINSI.faa'),'--out',str(RUN/'tree_input')])
    assert baseline=={str(p.relative_to(BASE)):sha(p) for p in BASE.rglob('*') if p.is_file()}
    manifest.update(status='ALIGNMENT_COMPLETE_TREE_PENDING', finished_utc=stamp(), package_hash_checks=len(checks), local_source_hash_checks=len(comparisons))
    save()


if __name__=='__main__':
    main()
