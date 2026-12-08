"""Replicate BEEP scoring on the independently qualified fungal P450 background."""
import argparse
import csv
import hashlib
import json
import re
import subprocess
from pathlib import Path

HERE=Path(__file__).resolve().parent
S=HERE/'background_scores'
F=HERE/'fungal_p450_background/analysis'
ROS=HERE.parents[2]/'rosc_project/coevolution/round1_scoring_freeze_20261127/scripts'
REF='MpaD_core_52_501'


def table(path):
    with path.open() as handle:
        return list(csv.DictReader(handle,delimiter='\t'))


def writecsv(path,header,rows):
    with path.open('w',newline='') as handle:
        writer=csv.writer(handle);writer.writerow(header);writer.writerows(rows)


def state():
    dec=json.loads((F/'decision.json').read_text())
    audit=json.loads((F.parent/'model_audit.json').read_text())
    assert audit['status']=='PASS' and dec['decision']=='GO' and dec['scope']=='fungal_p450_background'
    assert json.loads((HERE/'reviewed_union/analysis/decision.json').read_text())['decision']=='HOLD'
    return dec


def execute(args,path):
    with path.open('w') as log:
        subprocess.run([str(x) for x in args],stdout=log,stderr=subprocess.STDOUT,check=True)


def prepare():
    d=state()
    S.mkdir(exist_ok=True)
    w=table(F/'weights.tsv')
    records={}
    for line in (F/'model.faa').read_text().splitlines():
        if line.startswith('>'):
            name=line[1:].split()[0];records[name]=''
        else:
            records[name]+=line.strip()
    assert list(records)==[r['id'] for r in w] and next(iter(records))==REF
    (S/'external_weights.txt').write_text(''.join(r['weight']+'\n' for r in w))
    cols=[r for r in table(F/'columns.tsv') if r['status']=='kept']
    mapping=[(int(r['model_column']),int(r['fusion_position'])) for r in cols]
    writecsv(S/'position_map.csv',['model_position','ref_position'],mapping)
    a=set('ACDEFGHIKLMNPQRSTVWY')
    writecsv(S/'site_qc.csv',['model_position','ref_position','is_variable'],
             [(j,pos,int(len({s[j-1] for s in records.values()} & a)>1)) for j,pos in mapping])
    return d


def main():
    p=argparse.ArgumentParser()
    p.add_argument('step',choices=['prepare','dca','mip','compare'])
    p.add_argument('--plmc',default='plmc')
    args=p.parse_args()
    d=state()
    if args.step=='prepare':
        prepare()
    elif args.step=='mip':
        execute(['python3',ROS/'03_mip.py','--msa',F/'model.faa','--weights',S/'external_weights.txt',
                 '--position-map',S/'position_map.csv','--output',S/'mip_allpairs.csv'],S/'mip.log')
    elif args.step=='dca':
        le=.01*21*d['L']
        for cap in [100,200]:
            out=S/f'dca_{cap}'
            out.mkdir(exist_ok=False)
            cmd=[args.plmc,'-f',REF,'-g','-w',S/'external_weights.txt','-lh','0.01',
                 '-le',f'{le:.12g}','-m',str(cap),'-n','4','-c',out/'couplings.txt',F/'model.faa']
            execute(cmd,out/'optimizer.log')
            log=(out/'optimizer.log').read_text()
            iters=re.findall(r'^\s*(\d+)\s+\d+(?:\.\d+)?\s+',log,re.M)
            assert iters and 'Weights loaded successfully' in log
            last=[s for s in log.splitlines() if any(x in s.lower() for x in ['converg','termination','maximumiteration','minimumstep','rounding','line search'])]
            status=next((x for x in ['ROUNDING_ERROR','MINIMUMSTEP','MAXIMUMITERATION','MAXIMUMLINESEARCH','ALREADY_MINIMIZED','CONVERGENCE','SUCCESS'] if x in log.upper()),'UNCLASSIFIED')
            rec=dict(max_iterations=cap,actual_iterations=int(iters[-1]),termination_messages=last,
                     status=status,lambda_h=.01,lambda_e=le,threads=4,
                     source='debbiemarkslab/plmc@18c9e55e3bd2f14f4968be19a807b401996c929a',
                     parameters_precision='single; make all-openmp32',gap_mode=True,
                     binary_sha256=hashlib.sha256(Path(args.plmc).read_bytes()).hexdigest())
            (out/'status.json').write_text(json.dumps(rec,indent=2)+'\n')
            assert (out/'couplings.txt').stat().st_size
            (S/'primary_dca.txt').write_text(out.name+'\n')
            if status!='MAXIMUMITERATION':
                break
    else:
        out=S/(S/'primary_dca.txt').read_text().strip()
        execute(['python3',ROS/'04_compare.py','--mip',S/'mip_allpairs.csv','--plmc',out/'couplings.txt',
                 '--position-map',S/'position_map.csv','--site-qc',S/'site_qc.csv','--min-separation','6','--outdir',S/'comparison'],S/'comparison.log')


if __name__=='__main__':
    main()
