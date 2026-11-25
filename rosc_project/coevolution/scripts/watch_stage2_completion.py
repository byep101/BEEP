"""Wait for the existing IQ-TREE job, then validate and archive its outputs."""
from pathlib import Path
import datetime as dt, json, os, subprocess, sys, time, traceback

ROOT = Path(__file__).resolve().parents[3]
RUN = ROOT / 'rosc_project/coevolution/round2_alignment_phylogeny_20261124'
STATE = RUN / 'completion_worker.json'


def save(status, **extra):
    STATE.write_text(json.dumps(dict(status=status, pid=os.getpid(),
        updated_utc=dt.datetime.now(dt.timezone.utc).isoformat(), **extra), indent=2) + '\n')


def main():
    save('WAITING_FOR_EXISTING_IQTREE')
    missing = 0
    while True:
        execution = json.loads((RUN / 'phylogeny/execution.json').read_text())
        if 'returncode' in execution:
            if execution['returncode'] != 0:
                raise RuntimeError('IQ-TREE failed: ' + str(execution['returncode']))
            break
        active = subprocess.run(['pgrep', '-x', 'iqtree2'], stdout=subprocess.DEVNULL).returncode == 0
        missing = 0 if active else missing + 1
        if missing >= 3:
            raise RuntimeError('IQ-TREE stopped without a recorded completion; manual resume required')
        time.sleep(20)
    save('FINALIZING')
    subprocess.run([sys.executable, str(Path(__file__).with_name('finalize_stage2_run.py'))], check=True)
    save('COMPLETE', report='README.md', archive='../../reports/RosC_stage2_progress_bundle_20261125.zip')


if __name__ == '__main__':
    try:
        main()
    except Exception:
        save('FAILED_REQUIRES_REVIEW', error=traceback.format_exc())
        raise
