"""Run the unchanged supplied toolkit with recorded commands and failure status."""
from pathlib import Path
import argparse
import datetime as dt
import hashlib
import json
import subprocess
import sys


def stamp():
    return dt.datetime.now(dt.timezone.utc).isoformat()


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--run', type=Path, required=True)
    p.add_argument('--fasta', type=Path, required=True)
    a = p.parse_args()
    run, fasta = a.run.resolve(), a.fasta.resolve()
    project = Path(__file__).resolve().parents[2]
    kit = project / 'coevolution/toolkit_v1/RosC_Stage1_Toolkit'
    script = kit / 'rosc_stage1.py'
    raw = project / 'data/raw/ncbi'
    checks = {}
    for line in (kit / 'SOURCE_SHA256SUMS.txt').read_text().splitlines():
        expected, relative = line.split(maxsplit=1)
        actual = hashlib.sha256((kit / relative).read_bytes()).hexdigest()
        assert actual == expected, relative
        checks[relative] = actual
    commands = [
        ('smoke_test', [sys.executable, str(kit / 'tests/smoke.py')]),
        ('integration_mock_test', [sys.executable, str(kit / 'tests/integration_mock.py')]),
        ('normalize', [sys.executable, str(script), 'normalize', '--rosc',
                       str(raw / 'BAM35932.1_RosC_Micromonospora_rosaria_IFO13697.fasta'), '--rosd',
                       str(raw / 'BAM35933.1_RosD_Micromonospora_rosaria_IFO13697.fasta'),
                       '--inputs', str(fasta), '--out', str(run / '02_intake')]),
        ('screen', [sys.executable, str(script), 'screen', '--intake', str(run / '02_intake'),
                    '--out', str(run / '02_intake/screen'), '--threads', '4']),
        ('msa_neff', [sys.executable, str(script), 'msa-neff', '--fasta',
                      str(run / '02_intake/screen/rosc_provisional_plus_ref.faa'),
                      '--reference', str(run / '02_intake/rosc_ref.faa'), '--out', str(run), '--threads', '4']),
    ]
    status_path = run / 'execution_status.json'
    if status_path.exists():
        raise FileExistsError('Execution already started; inspect logs and choose a new run for reruns')
    status = dict(started_utc=stamp(), toolkit_source_hashes_verified=checks, commands=[],
                  status='RUNNING', stage_scope='homolog_MSA_Neff_only', MIp_DCA_run=False)
    for name, command in commands:
        logpath = run / 'logs' / (name + '.log')
        entry = dict(stage=name, argv=command, started_utc=stamp(), log=str(logpath.relative_to(run)))
        status['commands'].append(entry)
        status_path.write_text(json.dumps(status, indent=2) + '\n')
        print('START', name, flush=True)
        with logpath.open('x') as log:
            result = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT)
        entry.update(finished_utc=stamp(), returncode=result.returncode)
        print(logpath.read_text(), end='', flush=True)
        if result.returncode:
            status.update(status='FAILED', failed_stage=name)
            status_path.write_text(json.dumps(status, indent=2) + '\n')
            raise SystemExit(result.returncode)
        status_path.write_text(json.dumps(status, indent=2) + '\n')
    status.update(status='COMPUTATION_COMPLETE_PENDING_VALIDATION', completed_utc=stamp())
    status_path.write_text(json.dumps(status, indent=2) + '\n')


if __name__ == '__main__':
    main()
