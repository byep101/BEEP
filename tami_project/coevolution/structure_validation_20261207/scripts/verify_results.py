"""Independent standard-library verification of coordinates, ranks and denominators."""
import csv
import hashlib
import json
import math
from collections import Counter
from pathlib import Path

RUN=Path(__file__).resolve().parents[1]
PROJECT=RUN.parents[1]


def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))


def pdb_atoms(p):
    groups={}
    for line in p.read_text().splitlines():
        if line[:6].strip()!='ATOM' or line[21]!='A' or line[26]!=' ':continue
        if line[76:78].strip() in ['H','D'] or float(line[54:60])<=0:continue
        pos=int(line[22:26]);name=line[12:16].strip();occ=float(line[54:60]);alt=line[16]
        xyz=tuple(float(line[k:k+8]) for k in [30,38,46])
        group=groups.setdefault(pos,{})
        if name not in group or (-occ,alt)<(-group[name][0],group[name][1]):group[name]=(occ,alt,xyz)
    return groups


def main():
    verified_inputs=0
    for row in read(RUN/'input_provenance.csv'):
        p=PROJECT/row['path']
        assert hashlib.sha256(p.read_bytes()).hexdigest()==row['sha256'],p
        verified_inputs+=1
    out=RUN/'results/structure'
    pairs=read(out/'all_eligible_pairs_structural.csv')
    assert len(pairs)==75137
    assert len({(r['reference_i'],r['reference_j']) for r in pairs})==len(pairs)
    bymethod={m:sorted(pairs,key=lambda r:int(r[m+'_rank'])) for m in ['MIp','DCA']}
    selections={f'{m}_top{k}':rs[:k] for m,rs in bymethod.items() for k in [20,50,100,200,401]}
    selections['shared_top50']=[r for r in pairs if int(r['MIp_rank'])<=50 and int(r['DCA_rank'])<=50]
    assert len(selections['shared_top50'])==10
    errors=[];checked=0
    for code,pdbname in [('6XA2','6XA2_TamI_tirandamycinC_bound.pdb'),('6XA3','6XA3_TamI_ligand_free.pdb')]:
        atoms=pdb_atoms(PROJECT/'data/raw/pdb'/pdbname)
        to_check={(r['reference_i'],r['reference_j']):r for rs in [bymethod['MIp'][:100],bymethod['DCA'][:100]] for r in rs}
        for row in to_check.values():
            i,j=int(row['reference_i']),int(row['reference_j']);d=row[code+'_min_heavy_A']
            if i not in atoms or j not in atoms:
                assert d=='NA';continue
            distance=min(math.dist(a[2],b[2]) for a in atoms[i].values() for b in atoms[j].values())
            assert d!='NA' and abs(distance-float(d))<1e-10,(code,i,j,d,distance)
            errors.append(abs(distance-float(d)));checked+=1
        for row in read(out/'contact_summary_matched_null.csv'):
            if row['structure']!=code:continue
            selection=selections[row['selection']]
            valid=[float(r[code+'_min_heavy_A']) for r in selection if r[code+'_min_heavy_A']!='NA']
            assert len(selection)==int(row['total']) and len(valid)==int(row['evaluable'])
            assert sum(d<=5 for d in valid)==int(row['contacts'])
            assert abs(sum(d<=5 for d in valid)/len(valid)-float(row['fraction']))<1e-12
            # Independently verify exact-separation null mean using its analytic expectation.
            strata=[r for r in read(out/'null_strata.csv') if r['structure']==code and r['selection']==row['selection']]
            expected=sum(int(r['selected_pairs'])*int(r['pool_contacts'])/int(r['pool_pairs']) for r in strata)
            variance=sum(int(r['selected_pairs'])*(int(r['pool_contacts'])/int(r['pool_pairs']))*(1-int(r['pool_contacts'])/int(r['pool_pairs']))*(int(r['pool_pairs'])-int(r['selected_pairs']))/(int(r['pool_pairs'])-1) for r in strata if int(r['pool_pairs'])>1)
            assert abs(expected-float(row['null_mean_contacts']))<=6*math.sqrt(variance/10000)+1e-8
    for r in read(out/'paired_evaluable_contact_summary.csv'):
        assert sum(int(r[f]) for f in ['contact_in_both','contact_in_6XA2_only','contact_in_6XA3_only','noncontact_in_both'])==int(r['evaluable_in_both'])
    candidates=read(RUN/'results/dca_review/frozen_top50_union_candidate_review.csv')
    assert len(candidates)==90 and sum(int(r['frozen_shared_top50']) for r in candidates)==10
    assert all(r['optimizer_converged']=='False' for r in read(RUN/'results/dca_review/rank_stability_summary.csv'))
    report=dict(status='PASS',unchanged_input_files=verified_inputs,eligible_pairs=len(pairs),
        independent_PDB_distance_checks=checked,max_distance_disagreement_A=max(errors),
        checks=['frozen input byte hashes','independent PDB vs CIF top100 geometry',
                'all contact summary numerators and denominators','paired-evaluation contingency totals',
                'Monte Carlo null means vs analytic hypergeometric expectation',
                'frozen Top50 union and intersection sizes','optimizer nonconvergence labels'])
    (RUN/'verification.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))


if __name__=='__main__':main()
