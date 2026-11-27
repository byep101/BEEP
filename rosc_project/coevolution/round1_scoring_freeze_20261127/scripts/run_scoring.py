#!/usr/bin/env python3
"""Resume only completed steps with identical recorded input and script hashes."""
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
from datetime import datetime, timezone

RUN=Path(__file__).resolve().parents[1]
REPO=RUN.parents[2]
PLMC=Path('/home/byep101/software/plmc/bin/plmc')

def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for block in iter(lambda:f.read(1048576),b''): h.update(block)
    return h.hexdigest()

def now(): return datetime.now(timezone.utc).isoformat()

def save(m): (RUN/'run_manifest.json').write_text(json.dumps(m,indent=2,ensure_ascii=False)+'\n')

def execute(m,name,args,inputs,log):
    hashes={str(Path(p).relative_to(RUN)) if Path(p).is_relative_to(RUN) else str(p):sha(p) for p in inputs}
    previous=m['steps'].get(name)
    if previous and previous['exit_code']==0:
        assert previous['input_hashes']==hashes and previous['argv']==[str(a) for a in args], 'Changed completed step inputs'
        assert all((RUN/p).exists() and sha(RUN/p)==v for p,v in previous['output_hashes'].items()), 'Completed outputs changed'
        print('Resume verified:',name,flush=True); return
    row=dict(argv=[str(a) for a in args],input_hashes=hashes,started_utc=now(),exit_code=None)
    m['steps'][name]=row; save(m)
    with (RUN/log).open('w') as f:
        result=subprocess.run(row['argv'],stdout=f,stderr=subprocess.STDOUT,env={**os.environ,'OMP_NUM_THREADS':'4','MPLBACKEND':'Agg'})
    row.update(exit_code=result.returncode,finished_utc=now()); save(m)
    if result.returncode: raise RuntimeError(f'{name} failed: {result.returncode}; see {log}')
    print('Completed:',name,flush=True)

def mark_outputs(m,name,paths):
    m['steps'][name]['output_hashes']={str(p.relative_to(RUN)):sha(p) for p in paths if p.is_file()}
    save(m)

def optimizer(log):
    text=log.read_text()
    for status in ['MAXIMUMITERATION','MINIMUMSTEP','ROUNDING_ERROR','ALREADY_MINIMIZED','CONVERGENCE','SUCCESS']:
        if status in text: return status
    return 'UNCONFIRMED'

def valid_couplings(path,ref):
    import math
    seen=set()
    for line in path.read_text().splitlines():
        p=line.split()
        assert len(p)==6
        i,j=int(p[0]),int(p[2]); assert 1<=i<j<=len(ref)
        assert p[1]==ref[i-1] and p[3]==ref[j-1]
        assert all(math.isfinite(float(x)) for x in p[4:])
        assert (i,j) not in seen; seen.add((i,j))
    assert len(seen)==len(ref)*(len(ref)-1)//2

def main():
    if (RUN/'frozen_sha256.tsv').exists(): raise SystemExit('Frozen run: no mutations allowed')
    for d in ['input/source','logs','review','results/mip','results/dca','results/compare','results/structure','results/figures']:
        (RUN/d).mkdir(parents=True,exist_ok=True)
    manifest=RUN/'run_manifest.json'
    if not manifest.exists():
        s2=REPO/'rosc_project/coevolution/round2_alignment_phylogeny_20261124'
        sources=[s2/'evidence_all249/LINSI_diagnostic_projection/focus_cov70.faa',
            s2/'evidence_all249/LINSI_diagnostic_projection/column_map.tsv',
            s2/'evidence_all249/site_mapping_sensitivity.tsv',s2/'integrated_review/candidate_evidence_all249.tsv',
            REPO/'rosc_project/coevolution/round1_homolog_neff_20261116/00_reference/RosC_reference.faa',
            REPO/'rosc_project/data/raw/pdb/9VGM.cif',s2/'phylogeny/execution.json']
        source_rows=[]
        for p in sources:
            target=RUN/'input/source'/p.name
            shutil.copy2(p,target)
            source_rows.append(dict(source=str(p),copy=str(target.relative_to(RUN)),sha256=sha(p),bytes=p.stat().st_size))
        for name in ['03_mip.py','04_compare.py']:
            p=REPO/'txtc_project/coevolution/round1_pilot/TxtC_pipeline_starter/scripts'/name
            shutil.copy2(p,RUN/'scripts'/name)
            source_rows.append(dict(source=str(p),copy='scripts/'+name,sha256=sha(p),bytes=p.stat().st_size))
        plan=Path('/mnt/c/Users/31441/Downloads/RosC_第三阶段研究手册_20261126.docx')
        if plan.exists():
            target=RUN/'input/source/research_plan_v2.docx'; shutil.copy2(plan,target)
            source_rows.append(dict(source=str(plan),copy=str(target.relative_to(RUN)),sha256=sha(plan),bytes=plan.stat().st_size))
        (RUN/'input/source_commit.txt').write_bytes(subprocess.check_output(['git','rev-parse','HEAD'],cwd=REPO))
        (RUN/'input/local_status.txt').write_bytes(subprocess.check_output(['git','status','--short'],cwd=REPO))
        m=dict(started_utc=now(),timezone='Asia/Tokyo',freeze_status='IN_PROGRESS',score_status='NOT_RUN',
          functional_scope='RosC_reference_selected_P450_candidates',
          scope='Existing RosC-reference selected P450 candidate pool including TylI-similar members; no RosC-specific or unbiased complete-family claim',
          functional_specificity_status='HOLD',mask_rule='changed_mapping>0 OR RosD_addition_changed_count>0; occupancy>=0.7',
          reference='RosC_REF_BAM35932.1',sources=source_rows,
          software={k:importlib.metadata.version(k) for k in ['numpy','pandas','scipy','biopython','matplotlib']},
          python=platform.python_version(),platform=platform.platform(),
          plmc=dict(binary=str(PLMC),binary_sha256=sha(PLMC),lambda_h=0.01,lambda_e_formula='0.01*21*L',threads=4,
                    flags=['-f RosC_REF_BAM35932.1','-g'],score='column 6 APC-corrected Frobenius CN; no second APC'),
          lambda_sensitivity={'0.5x':'deferred','2x':'deferred'},
          old_tree_status=json.loads((RUN/'input/source/execution.json').read_text())['status'],steps={})
        help_result=subprocess.run([str(PLMC),'-h'],stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
        (RUN/'logs/plmc_help.txt').write_bytes(help_result.stdout)
        save(m)
    else: m=json.loads(manifest.read_text())
    for row in m['sources']:
        assert sha(RUN/row['copy'])==row['sha256']
    execute(m,'boundary_tests',[sys.executable,RUN/'scripts/test_prepare_rosc_round1.py'],
            [RUN/'scripts/prepare_rosc_round1.py',RUN/'scripts/test_prepare_rosc_round1.py'],'logs/boundary_tests.log')
    mark_outputs(m,'boundary_tests',[RUN/'logs/boundary_tests.log'])
    execute(m,'prepare',[sys.executable,RUN/'scripts/prepare_rosc_round1.py'],
            [RUN/'scripts/prepare_rosc_round1.py']+list((RUN/'input/source').glob('*')),'logs/prepare.log')
    mark_outputs(m,'prepare',[p for p in (RUN/'input').glob('*') if p.is_file()])
    qc=json.loads((RUN/'input/qc.json').read_text());m['model']=qc;save(m)
    execute(m,'mip',[sys.executable,RUN/'scripts/03_mip.py','--msa',RUN/'input/focus.faa','--weights',RUN/'input/weights.txt',
            '--position-map',RUN/'input/position_map.csv','--output',RUN/'results/mip/mip_allpairs.csv'],
            [RUN/'scripts/03_mip.py',RUN/'input/focus.faa',RUN/'input/weights.txt',RUN/'input/position_map.csv'],'logs/mip.log')
    mark_outputs(m,'mip',list((RUN/'results/mip').glob('*'))+[RUN/'logs/mip.log'])
    from Bio import SeqIO
    reference=str(next(r for r in SeqIO.parse(RUN/'input/focus.faa','fasta') if r.id==m['reference']).seq)
    le=0.01*21*qc['L']; m['plmc']['lambda_e']=le;save(m)
    primary=None
    for cap,dirname in [(100,'dca'),(200,'dca_200')]:
        folder=RUN/'results'/dirname;folder.mkdir(exist_ok=True)
        args=[PLMC,'-f',m['reference'],'-g','-w',RUN/'input/weights.txt','-lh','0.01','-le',f'{le:.12g}',
              '-m',str(cap),'-n','4','-c',folder/'plmc_couplings.txt','-o',folder/'plmc.params',RUN/'input/focus.faa']
        name=f'dca_{cap}'
        try:
            execute(m,name,args,[PLMC,RUN/'input/weights.txt',RUN/'input/focus.faa'],f'logs/plmc_{cap}.log')
            valid_couplings(folder/'plmc_couplings.txt',reference)
            assert (folder/'plmc.params').stat().st_size>0
            (folder/'exit_code.txt').write_text('0\n')
            mark_outputs(m,name,list(folder.glob('*'))+[RUN/f'logs/plmc_{cap}.log'])
            primary=dirname
        except Exception as error:
            m['steps'][name]['technical_error']=str(error);save(m)
            if primary is None: raise
            break
        status=optimizer(RUN/f'logs/plmc_{cap}.log')
        m['steps'][name]['optimizer_status']=status;save(m)
        if cap==100 and status=='MAXIMUMITERATION': continue
        break
    cap=100 if primary=='dca' else 200
    status=m['steps'][f'dca_{cap}']['optimizer_status']
    m['plmc'].update(primary_directory='results/'+primary,iterations_cap=cap,optimizer_status=status,
                     optimizer_converged=status in ['CONVERGENCE','SUCCESS','ALREADY_MINIMIZED'],
                     optimization_review_required=status not in ['CONVERGENCE','SUCCESS','ALREADY_MINIMIZED'])
    save(m)
    execute(m,'compare',[sys.executable,RUN/'scripts/04_compare.py','--mip',RUN/'results/mip/mip_allpairs.csv',
            '--plmc',RUN/'results'/primary/'plmc_couplings.txt','--position-map',RUN/'input/position_map.csv',
            '--site-qc',RUN/'input/site_qc.csv','--outdir',RUN/'results/compare','--min-separation','6'],
            [RUN/'scripts/04_compare.py',RUN/'results/mip/mip_allpairs.csv',RUN/'results'/primary/'plmc_couplings.txt',
             RUN/'input/position_map.csv',RUN/'input/site_qc.csv'],'logs/compare.log')
    mark_outputs(m,'compare',list((RUN/'results/compare').glob('*'))+[RUN/'logs/compare.log'])
    m['score_status']='GENERATED_PENDING_FINAL_VALIDATION';save(m)
    print('Scoring and comparison complete',flush=True)

if __name__=='__main__': main()
