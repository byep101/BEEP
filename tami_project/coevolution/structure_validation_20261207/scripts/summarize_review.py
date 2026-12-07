"""Compare diagnostic DCA runs to frozen rankings and build reproducible review tables."""
import csv
import hashlib
import json
import math
from pathlib import Path
import numpy as np
from scipy.stats import spearmanr

RUN=Path(__file__).resolve().parents[1]
PROJECT=RUN.parents[1]
FROZEN=PROJECT/'coevolution/round2/TamI_round2_supplemental_search_v1'


def read(p,delimiter=','):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f,delimiter=delimiter))


def write(p,records):
    fields=list(dict.fromkeys(k for r in records for k in r))
    with p.open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields,lineterminator='\n');w.writeheader();w.writerows(records)


def main():
    out=RUN/'results/dca_review'
    pairs=read(RUN/'results/structure/all_eligible_pairs_structural.csv')
    keys=[(int(r['reference_i']),int(r['reference_j'])) for r in pairs]
    frozen=np.array([float(r['DCA_CN']) for r in pairs])
    frozen_order=sorted(range(len(keys)),key=lambda k:(-frozen[k],*keys[k]))
    miptop={k for k,r in enumerate(pairs) if int(r['MIp_rank'])<=50}
    summaries=json.loads((out/'run_summaries.json').read_text())
    ranks={};values={};comparisons=[];contacts=[];known=[]
    for s in summaries:
        label=s['label']
        table={(int(r['reference_i']),int(r['reference_j'])):float(r['cn']) for r in read(out/label/'DCA_pairs.csv')}
        scores=np.array([table[key] for key in keys]);values[label]=scores
        order=sorted(range(len(keys)),key=lambda k:(-scores[k],*keys[k]))
        ranks[label]={k:n for n,k in enumerate(order,1)}
        row=dict(label=label,lambda_J_effective=s['lambda_J_effective'],optimizer_status=s['optimization_status'],
            iterations=s['iterations_completed'],final_cond=s['final_cond'],
            optimizer_converged=s['optimizer_converged'],
            Spearman_vs_frozen=float(spearmanr(scores,frozen).statistic),
            max_abs_CN_difference=float(np.max(np.abs(scores-frozen))),
            shared_with_MIp_top50=len(set(order[:50])&miptop))
        for n in [20,50,100,200]:
            row[f'top{n}_overlap_vs_frozen']=len(set(order[:n])&set(frozen_order[:n]))
        comparisons.append(row)
        for code in ['6XA2','6XA3']:
            for n in [20,50,100]:
                ds=[float(pairs[k][code+'_min_heavy_A']) for k in order[:n] if pairs[k][code+'_min_heavy_A']!='NA']
                contacts.append(dict(label=label,structure=code,top_k=n,evaluable=len(ds),contacts=sum(d<=5 for d in ds),fraction=sum(d<=5 for d in ds)/len(ds)))
        best={}
        for k,(i,j) in enumerate(keys):
            for p in [i,j]:
                if p not in best or scores[k]>scores[best[p]]:best[p]=k
        for p in [101,244,295]:
            k=best[p]
            known.append(dict(label=label,site='L'+str(p),residue_rank=1+sum(scores[b]>scores[k] for b in best.values()),
                best_partner=next(q for q in keys[k] if q!=p),best_pair_rank=ranks[label][k]))
    write(out/'rank_stability_summary.csv',comparisons)
    write(out/'diagnostic_contact_summary.csv',contacts)
    write(out/'known_Leu_diagnostic_ranks.csv',known)
    # Candidate table is frozen Top50 union; reruns annotate rather than redefine it.
    candidates=[]
    for k,r in enumerate(pairs):
        if int(r['MIp_rank'])>50 and int(r['DCA_rank'])>50:continue
        record=dict(r)
        for label in ranks:record[label+'_rank']=ranks[label][k]
        record['in_all_diagnostic_DCA_top50']=int(all(ranks[label][k]<=50 for label in ranks))
        record['frozen_shared_top50']=int(int(r['MIp_rank'])<=50 and int(r['DCA_rank'])<=50)
        record['contact_both_conformations']=int(r['6XA2_contact5A']=='1' and r['6XA3_contact5A']=='1')
        record['substrate_near_endpoint']=int(float(r['closest_endpoint_to_substrate_A'])<=5) if r['closest_endpoint_to_substrate_A']!='NA' else 'NA'
        record['review_class']=('pocket_near_consensus_contact' if record['frozen_shared_top50'] and record['contact_both_conformations'] and record['substrate_near_endpoint'] else
            'consensus_contact_both_conformations' if record['frozen_shared_top50'] and record['contact_both_conformations'] else
            'consensus_conformation_dependent' if record['frozen_shared_top50'] and r['6XA2_contact5A']=='1' else
            'consensus_noncontact_review' if record['frozen_shared_top50'] else 'single_method_candidate')
        candidates.append(record)
    candidates.sort(key=lambda r:(0 if r['frozen_shared_top50'] else 1,min(int(r['MIp_rank']),int(r['DCA_rank'])),int(r['reference_i']),int(r['reference_j'])))
    assert len(candidates)==90
    write(out/'frozen_top50_union_candidate_review.csv',candidates)
    write(out/'frozen_consensus_stability.csv',[r for r in candidates if r['frozen_shared_top50']])
    # Input provenance records bytes as stored locally plus the manual's CRLF-canonical score hashes.
    paths=[FROZEN/'07_coevolution/MIp_pairs.csv',FROZEN/'07_coevolution/dca/DCA_pairs.csv',
        FROZEN/'07_coevolution/mi_summary.json',FROZEN/'07_coevolution/dca/dca_summary.json',
        FROZEN/'07_coevolution/dca/raw_couplings.txt.log',FROZEN/'07_coevolution/dca/iterations.csv',
        FROZEN/'07_coevolution/site_entropy.tsv',
        *[FROZEN/'06_final_msa/prepare'/f for f in ['focus_cov70.faa','weights.txt','column_map.tsv','input_qc.json']],
        PROJECT/'data/raw/ncbi/ADC79647.1_TamI_Streptomyces_307-9.fasta',
        *[PROJECT/'data/raw/pdb'/f for f in ['6XA2.cif','6XA3.cif','6XA2_TamI_tirandamycinC_bound.pdb','6XA3_TamI_ligand_free.pdb']]]
    provenance=[]
    for p in paths:
        raw=p.read_bytes()
        provenance.append(dict(path=p.relative_to(PROJECT).as_posix(),bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest(),
            sha256_CRLF_canonical=hashlib.sha256(raw.replace(b'\r\n',b'\n').replace(b'\n',b'\r\n')).hexdigest()))
    write(RUN/'input_provenance.csv',provenance)
    print(json.dumps(comparisons,indent=2))


if __name__=='__main__':main()
