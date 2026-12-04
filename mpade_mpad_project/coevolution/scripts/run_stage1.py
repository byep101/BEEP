"""Resume one submitted search, retrieve full sequences, and execute supplied analysis."""
import json
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
RUN = BASE/'round1_stage1_01'
MODEL = BASE/'resources/pfam37/Pfam-A.hmm.gz'
STATUS = RUN/'execution_status.json'


def now():
    return datetime.now(timezone.utc).isoformat()


def main():
    state = dict(started_utc=now(),status='RUNNING',stages=[],MIp_DCA_run=False)
    def save():
        STATUS.write_text(json.dumps(state,indent=2)+'\n')
    def command(name,argv):
        item = dict(stage=name,argv=argv,started_utc=now())
        state['stages'].append(item);save()
        print('START',name,flush=True)
        with (RUN/(name+'.log')).open('a') as out:
            result = subprocess.run(argv,stdout=out,stderr=subprocess.STDOUT)
        item.update(returncode=result.returncode,finished_utc=now());save()
        if result.returncode:
            raise RuntimeError(name+' failed; inspect saved log')
    try:
        deadline = time.monotonic()+30*60
        while True:
            record = json.loads((RUN/'url_api/search_record.json').read_text())
            status = record['status']
            print('NCBI',status,now(),flush=True)
            if status in {'READY','RETRIEVED'}:
                break
            if status in {'FAILED','UNKNOWN'}:
                raise RuntimeError('Search state '+status)
            if time.monotonic()>deadline:
                raise TimeoutError('Search did not finish in 30 minutes; resume same RID')
            last = record.get('last_checked_utc',record['submitted_utc'])
            elapsed = (datetime.now(timezone.utc)-datetime.fromisoformat(last)).total_seconds()
            if elapsed<61:
                time.sleep(min(30,61-elapsed))
                continue
            command('poll',[sys.executable,str(BASE/'scripts/search_url_api.py'),'poll',str(RUN)])
        if not (RUN/'hits.xml').exists():
            command('retrieve',[sys.executable,str(BASE/'scripts/search_url_api.py'),'retrieve',str(RUN)])
        if not (RUN/'full_sequence_validation.json').exists():
            command('fetch',[sys.executable,str(BASE/'scripts/fetch_full_sequences.py'),str(RUN)])
        deadline = time.monotonic()+20*60
        while not (MODEL.exists() and (MODEL.parent/'provenance.json').exists()):
            if time.monotonic()>deadline:
                raise TimeoutError('Pfam download incomplete; resume after integrity verification')
            print('WAITING_FOR_VERIFIED_PFAM',now(),flush=True)
            time.sleep(30)
        provenance = json.loads((MODEL.parent/'provenance.json').read_text())
        if provenance['verified_md5']!='8272c3f18626bc300ed7cc00e86bad40':
            raise ValueError('Unverified model release')
        if not (RUN/'analysis').exists():
            command('analyze',[sys.executable,str(BASE/'toolkit_stage1_20261204/mpad_stage1.py'),
                               'analyze',str(RUN),'--pfam',str(MODEL)])
        state.update(status='ANALYSIS_COMPLETE_PENDING_VALIDATION',finished_utc=now())
        save()
        print((RUN/'analysis/decision.json').read_text(),flush=True)
    except TimeoutError as exc:
        state.update(status='PENDING_REMOTE_RESULT' if not (RUN/'hits.xml').exists() else 'PENDING_RESOURCE',
                     local_wait_limit_reached=True,error=repr(exc),finished_utc=now())
        save()
        print(str(exc),flush=True)
    except Exception as exc:
        state.update(status='FAILED',error=repr(exc),finished_utc=now());save()
        raise


if __name__=='__main__':
    main()
