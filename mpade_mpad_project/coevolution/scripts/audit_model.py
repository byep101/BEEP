"""Independent model/weights audit for either explicitly identified source cohort."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path


def fasta(path):
    records={}
    for line in path.read_text().splitlines():
        if line.startswith('>'):
            name=line[1:].split()[0];assert name not in records;records[name]=''
        else:
            records[name]+=line.strip()
    return records


def table(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter='\t'))


def main():
    p=argparse.ArgumentParser();p.add_argument('run',type=Path);a=p.parse_args()
    out=a.run/'analysis';d=json.loads((out/'decision.json').read_text())
    for line in (out/'SHA256SUMS').read_text().splitlines():
        expected,name=line.split(maxsplit=1)
        assert hashlib.sha256((out/name).read_bytes()).hexdigest()==expected,name
    model=fasta(out/'model.faa');aligned=fasta(out/'aligned.faa')
    columns=table(out/'columns.tsv');kept=[c for c in columns if c['status']=='kept']
    N,L=len(model),len(kept);assert N==d['N'] and L==d['L']
    assert [int(c['fusion_position']) for c in columns]==list(range(52,502))
    assert len(set(model.values()))==N and all(len(s)==L for s in model.values())
    for name,s in model.items():
        expected=''.join(aligned[name][int(c['msa_column'])-1] for c in kept)
        expected=''.join(c if c in 'ACDEFGHIKLMNPQRSTVWY' else '-' for c in expected)
        assert s==expected and sum(x!='-' for x in s)>=.7*L-1e-9
        for pos,aa in {364:'E',367:'R',449:'C'}.items():
            j=next(int(c['model_column'])-1 for c in kept if int(c['fusion_position'])==pos)
            assert s[j]==aa
    for j,c in enumerate(kept):
        occupancy=sum(s[j]!='-' for s in model.values())/N
        assert occupancy>=.7 and abs(occupancy-float(c['occupancy']))<1e-12
    neighbors={n:0 for n in model}
    for name,left in model.items():
        for right in model.values():
            common=[(x,y) for x,y in zip(left,right) if x!='-' and y!='-']
            if len(common)>=.7*L-1e-9 and sum(x==y for x,y in common)>=.8*len(common)-1e-9:
                neighbors[name]+=1
    weights=table(out/'weights.tsv')
    assert [r['id'] for r in weights]==list(model)
    for row in weights:
        assert neighbors[row['id']]==int(row['neighbors'])
        assert abs(float(row['weight'])-1/neighbors[row['id']])<1e-12
    neff=math.fsum(1/c for c in neighbors.values())
    assert abs(neff-d['Neff'])<1e-12 and abs(neff/L-d['Neff_over_L'])<1e-12
    assert d['decision']==('GO' if N>=2 and L>=315 and neff/L>=.3 else 'HOLD')
    result=dict(status='PASS',N=N,L=L,Neff=neff,Neff_over_L=neff/L,decision=d['decision'],
        checks=['analysis file hashes','reference coordinate range','model projection','exact row deduplication',
                'row/column 70 percent thresholds','three anchor columns','independent all-pairs neighbor counts and weights',
                'Neff and GO/HOLD gate'])
    (a.run/'model_audit.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))


if __name__=='__main__':
    main()
