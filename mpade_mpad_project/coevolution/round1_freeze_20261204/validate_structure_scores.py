"""Independent numerical checks and AFDB contact audit for the broad background."""
import csv
import hashlib
import json
import math
from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist
from scipy.stats import spearmanr
from score_background import HERE,S,F,REF,table

P=HERE/'background_structure'
AA=dict(zip('ALA ARG ASN ASP CYS GLU GLN GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split(),
            'ARNDCEQGHILKMFPSTWYV'))


def fasta(path):
    rows={}
    for line in path.read_text().splitlines():
        if line.startswith('>'):
            key=line[1:].split()[0];rows[key]=''
        elif line:
            rows[key]+=line.strip()
    return rows


def structure():
    meta=json.loads((P/'afdb_metadata.json').read_text())[0]
    full=fasta(HERE.parent/'round1_stage1_01/reference.faa')['DAA35181.1']
    assert meta['uniprotAccession']=='I7LRH3' and meta['uniprotSequence']==full
    atoms=defaultdict(list); residues={}; plddt={}
    for row in (P/'I7LRH3.pdb').read_text().splitlines():
        if not row.startswith('ATOM  ') or row[21]!='A' or row[16] not in (' ','A') or row[76:78].strip() in ('H','D'):
            continue
        assert row[26]==' '
        pos=int(row[22:26]);residues[pos]=AA[row[17:20]]
        atoms[pos].append([float(row[a:b]) for a,b in [(30,38),(38,46),(46,54)]])
        if row[12:16].strip()=='CA':
            plddt[pos]=float(row[60:66])
    assert sorted(residues)==list(range(1,854)) and ''.join(residues[i] for i in sorted(residues))==full
    mapping=[(int(r['fusion_position']),r['model_column'],r['status']) for r in table(F/'columns.tsv')]
    with (P/'coordinate_map.tsv').open('w') as out:
        out.write('fusion_position\tmodel_column\tmodel_status\tchain\tresidue\tCA_pLDDT\n')
        for i,j,s in mapping:
            out.write(f'{i}\t{j}\t{s}\tA\t{residues[i]}\t{plddt[i]}\n')
    ids=[];coords=[]
    for i,_,s in mapping:
        if s=='kept':
            coords.extend(atoms[i]);ids.extend([i]*len(atoms[i]))
    pairs=cKDTree(coords).query_pairs(5.0,output_type='ndarray')
    # Verify the inclusive cutoff explicitly using deposited coordinates.
    xyz=np.asarray(coords)
    contacts=set()
    for a,b in pairs:
        if ids[a]!=ids[b] and np.linalg.norm(xyz[a]-xyz[b])<=5.0+1e-10:
            contacts.add(tuple(sorted([ids[a],ids[b]])))
    return atoms,plddt,contacts


def main():
    data=pd.read_csv(S/'comparison/ranked_comparison.csv')
    source=pd.read_csv(S/'mip_allpairs.csv')
    L=len(table(F/'columns.tsv'))
    assert L==450
    msa=fasta(F/'model.faa'); names=list(msa); L=len(msa[REF]); n=len(msa)
    neff=math.fsum(float(r['weight']) for r in table(F/'weights.tsv'))
    assert n==480 and L==437
    nc=L*(L-1)//2
    assert len(source)==nc and not source.duplicated(['model_i','model_j']).any()
    assert np.isfinite(source[['MI_raw','APC','MIp']].to_numpy()).all()
    assert np.allclose(source.MI_raw-source.APC,source.MIp,rtol=1e-6,atol=2e-8)
    primary=(S/'primary_dca.txt').read_text().strip()
    ref=msa[REF];scores={}; allrows=set(zip(source.model_i,source.model_j))
    for line in (S/primary/'couplings.txt').read_text().splitlines():
        if not line.strip() or line.startswith('#'):continue
        i,a,j,b,_,v=line.split();i=int(i);j=int(j);sc=float(v)
        assert i<j and ref[i-1]==a and ref[j-1]==b and math.isfinite(sc) and (i,j) not in scores
        scores[i,j]=sc
    assert set(scores)==allrows and len(scores)==nc
    cols={int(r['model_column']):int(r['fusion_position']) for r in table(F/'columns.tsv') if r['status']=='kept'}
    variable={j for j in cols if len({s[j-1] for s in msa.values()}-{'-'})>1}
    elig={(i,j) for i,j in allrows if i in variable and j in variable and cols[j]-cols[i]>=6}
    assert elig==set(zip(data.model_i,data.model_j)) and len(elig)==len(data)
    assert all(np.isclose(scores[r.model_i,r.model_j],r.CN) and cols[r.model_i]==r.ref_i and cols[r.model_j]==r.ref_j for r in data.itertuples())
    # Independent empirical MI for a fixed deterministic spread of pairs; APC from all raw cells.
    weights=np.array([float(r['weight']) for r in table(F/'weights.tsv')])/neff
    mat=np.zeros((L,L))
    for r in source.itertuples():
        mat[r.model_i-1,r.model_j-1]=mat[r.model_j-1,r.model_i-1]=r.MI_raw
    mean=mat.sum(axis=1)/(L-1)
    assert np.allclose(np.outer(mean,mean)[np.triu_indices(L,1)]/mean.mean(),source.APC,rtol=2e-7,atol=2e-9)
    for r in source.iloc[np.linspace(0,len(source)-1,19,dtype=int)].itertuples():
        a=Counter();b=Counter();both=Counter()
        for name,w in zip(names,weights):
            x,y=msa[name][r.model_i-1],msa[name][r.model_j-1]
            a[x]+=w;b[y]+=w;both[x,y]+=w
        mi=sum(p*math.log(p/(a[x]*b[y])) for (x,y),p in both.items())
        assert math.isclose(mi,r.MI_raw,abs_tol=2e-9)
    atoms,conf,contacts=structure()
    ranked={k:data.sort_values([k,'model_i','model_j'],ascending=[False,True,True]) for k in ['MIp','CN']}
    overlap={}
    for size in [20,50,100]:
        top=[set(zip(f.head(size).ref_i,f.head(size).ref_j)) for f in ranked.values()]
        overlap[str(size)]=len(top[0]&top[1])
    topstats={}; rows=[]
    for method,f in ranked.items():
        topstats[method]={}
        for size in [20,50,100]:
            observed=conf_evaluable=conf_contact=0
            for rank,r in enumerate(f.head(size).itertuples(),1):
                i,j=r.ref_i,r.ref_j
                dist=float(cdist(atoms[i],atoms[j]).min())
                touch=dist<=5.0+1e-10; valid=min(conf[i],conf[j])>=70
                assert touch==((i,j) in contacts)
                observed+=int(touch);conf_evaluable+=int(valid);conf_contact+=int(valid and touch)
                if size==100:
                    rows.append([method,rank,i,j,round(dist,4),conf[i],conf[j],int(touch),int(valid)])
            topstats[method][str(size)]=dict(contacts=observed,evaluable=size,both_pLDDT70=conf_evaluable,
                                            contacts_both_pLDDT70=conf_contact)
    with (P/'top100_contact_validation.tsv').open('w') as out:
        w=csv.writer(out,delimiter='\t',lineterminator='\n')
        w.writerow(['method','rank','ref_i','ref_j','min_heavy_A','pLDDT_i','pLDDT_j','contact_le5A','both_pLDDT_ge70']);w.writerows(rows)
    baseline={(cols[i],cols[j]) for i,j in elig}
    status=json.loads((S/primary/'status.json').read_text())
    out=dict(scope='fungal_p450_background',model_N=n,L=L,Neff=neff,all_pairs_each=nc,
             eligible_pairs=len(elig),spearman=float(spearmanr(data.MIp,data.CN).statistic),overlap=overlap,
             optimizer=status,structure=dict(model='AF-I7LRH3-F1 v6',exact_sequence_length=853,
             chain='A',scoreable_coords=L,all_eligible_contacts=len(baseline&contacts),all_eligible=len(baseline),
             top_contacts=topstats),checks='PASS')
    (HERE/'background_validation.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))


if __name__=='__main__':
    main()
