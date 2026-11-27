#!/usr/bin/env python3
"""Independent, non-mutating scientific checks; write validation only with --write."""
import argparse
import csv
import hashlib
import json
import re
from pathlib import Path
import struct
from datetime import datetime, timezone
import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.SeqUtils import seq1
from scipy.stats import spearmanr

RUN=Path(__file__).resolve().parents[1]

def sha(p):
    h=hashlib.sha256()
    with Path(p).open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--write',action='store_true');args=ap.parse_args()
    if args.write and (RUN/'frozen_sha256.tsv').exists():raise SystemExit('Frozen run: read-only validation only')
    checks={}
    def check(label,condition):
        checks[label]=bool(condition)
        assert condition,label
    m=json.loads((RUN/'run_manifest.json').read_text());qc=json.loads((RUN/'input/qc.json').read_text())
    source=[]
    for row in m['sources']:
        check('source_copy_'+row['copy'],sha(RUN/row['copy'])==row['sha256'])
        check('original_source_unchanged_'+row['copy'],sha(row['source'])==row['sha256'])
        source.append(row['sha256'])
    records=list(SeqIO.parse(RUN/'input/focus.faa','fasta')); ids=[r.id for r in records];seqs=[str(r.seq) for r in records]
    N,L=len(ids),len(seqs[0]);a=np.array([list(s) for s in seqs]);refid='RosC_REF_BAM35932.1'
    check('unique_IDs_equal_lengths_standard_characters',len(set(ids))==N and {len(s) for s in seqs}=={L} and all(set(s)<=set('-ACDEFGHIKLMNPQRSTVWY') for s in seqs))
    check('no_final_projection_duplicates',len(set(seqs))==N)
    check('row_column_coverage',np.all(10*(a!='-').sum(axis=0)>=7*N) and np.all(10*(a!='-').sum(axis=1)>=7*L))
    pm=pd.read_csv(RUN/'input/position_map.csv');pmap=dict(zip(pm.model_position,pm.ref_position))
    ref=str(next(SeqIO.parse(RUN/'input/source/RosC_reference.faa','fasta')).seq)
    check('model_reference_coordinates',len(ref)==405 and list(pm.model_position)==list(range(1,L+1)) and pm.ref_position.is_unique and pm.ref_position.between(1,405).all() and pm.ref_position.is_monotonic_increasing)
    check('reference_letters',seqs[ids.index(refid)]==''.join(ref[p-1] for p in pm.ref_position) and list(pm.ref_aa)==[ref[p-1] for p in pm.ref_position])
    sensitivity=pd.read_csv(RUN/'input/source/site_mapping_sensitivity.tsv',sep='\t')
    bad=set(sensitivity.loc[(sensitivity.changed_mapping>0)|(sensitivity.RosD_addition_changed_count>0),'reference_position'])
    origmap=pd.read_csv(RUN/'input/source/column_map.tsv',sep='\t')
    expected=origmap[origmap.model_column.notna() & ~origmap.reference_position.isin(bad)]
    check('predeclared_stable_mask',len(bad)==92 and len(expected)==313 and list(pm.ref_position)==list(expected.reference_position) and 176 not in pmap.values())
    original={r.id:str(r.seq) for r in SeqIO.parse(RUN/'input/source/focus_cov70.faa','fasta')}
    check('members_and_projected_source_characters',list(original)==ids and all(seqs[k]==''.join(original[name][int(c)-1] for c in expected.model_column) for k,name in enumerate(ids)))
    audit=pd.read_csv(RUN/'input/mask_audit.tsv',sep='\t')
    check('all_405_positions_audited',list(audit.ref_position)==list(range(1,406)) and set(audit.loc[audit.status=='excluded_alignment_uncertainty','ref_position'])==bad)
    # Deliberately independent scalar pair loop, without importing preprocessing functions.
    count=[0]*N
    for i in range(N):
        for j in range(i,N):
            shared=ident=0
            for x,y in zip(seqs[i],seqs[j]):
                if x!='-' and y!='-':shared+=1;ident+=int(x==y)
            if shared*10>=L*7 and ident*5>=shared*4:
                count[i]+=1
                if i!=j:count[j]+=1
    expected_weights=np.array([1/c for c in count]);w=np.loadtxt(RUN/'input/weights.txt')
    ordered=pd.read_csv(RUN/'input/sequence_weights.tsv',sep='\t')
    check('external_weights_and_order',len(w)==N and np.isfinite(w).all() and (w>0).all() and np.allclose(w,expected_weights,rtol=0,atol=1e-14) and list(ordered.sequence_id)==ids and list(ordered.neighbor_count)==count and np.allclose(ordered.weight,w,atol=1e-14))
    check('Neff_recomputed',abs(sum(expected_weights)-qc['Neff'])<1e-10 and abs(sum(expected_weights)/L-qc['Neff_per_L'])<1e-12)
    sq=pd.read_csv(RUN/'input/site_qc.csv');variable={i+1 for i in range(L) if len(set(a[:,i])-{'-'})>1}
    check('site_QC',list(sq.model_position)==list(range(1,L+1)) and list(sq.ref_position)==list(pm.ref_position) and list(sq.ref_aa)==list(pm.ref_aa) and set(sq.loc[sq.is_variable==1,'model_position'])==variable and np.allclose(sq.non_gap_fraction,(a!='-').mean(axis=0)))
    expected_pairs={(i,j) for i in range(1,L+1) for j in range(i+1,L+1)}
    mip=pd.read_csv(RUN/'results/mip/mip_allpairs.csv')
    primary=RUN/m['plmc']['primary_directory'];dca=[]
    refmodel=seqs[ids.index(refid)]
    for line in (primary/'plmc_couplings.txt').read_text().splitlines():
        p=line.split();assert len(p)==6
        i,j=int(p[0]),int(p[2]);assert 1<=i<j<=L and p[1]==refmodel[i-1] and p[3]==refmodel[j-1]
        assert np.isfinite([float(p[4]),float(p[5])]).all()
        dca.append((i,j,float(p[5])))
    dc=pd.DataFrame(dca,columns=['model_i','model_j','CN'])
    check('DCA_complete_unique_finite_reference_letters',len(dc)==len(expected_pairs) and set(zip(dc.model_i,dc.model_j))==expected_pairs)
    check('MIp_complete_unique_finite',len(mip)==len(expected_pairs) and set(zip(mip.model_i,mip.model_j))==expected_pairs and np.isfinite(mip[['MI_raw','APC','MIp']]).all().all())
    check('MIp_reference_mapping',all(r.ref_i==pmap[r.model_i] and r.ref_j==pmap[r.model_j] for r in mip.itertuples()))
    matrix=np.zeros((L,L))
    for r in mip.itertuples():matrix[r.model_i-1,r.model_j-1]=matrix[r.model_j-1,r.model_i-1]=r.MI_raw
    means=matrix.sum(axis=1)/(L-1);grand=means.mean()
    check('MIp_APC_all_offdiagonal',np.allclose(mip.APC,[means[i-1]*means[j-1]/grand for i,j in zip(mip.model_i,mip.model_j)],rtol=1e-8,atol=1e-9) and np.allclose(mip.MIp,mip.MI_raw-mip.APC,atol=2e-9))
    binary=primary/'plmc.params'
    with binary.open('rb') as f:
        dim=struct.unpack('<5i',f.read(20));params=struct.unpack('<5f',f.read(20));bl,bq,bn,invalid,iteration_cap=dim
        alphabet=f.read(bq).decode();bw=np.fromfile(f,dtype='<f4',count=bn+invalid)
        target=f.read(bl).decode();offset=np.fromfile(f,dtype='<i4',count=bl)
        numeric=np.fromfile(f,dtype='<f4')
    expected_bytes=40+bq+4*(bn+invalid)+bl+4*bl+4*(2*bl*bq+bl*(bl-1)*bq*bq)
    check('plmc_binary_complete_finite',dim[:4]==(L,20,N,0) and binary.stat().st_size==expected_bytes and np.isfinite(numeric).all())
    # OutputParametersFull writes inverse weights (neighbor counts), and the
    # configured maxIter, rather than raw weights or the actual iterations.
    check('plmc_binary_reference_inverse_weights_parameters',target==refmodel and alphabet=='ACDEFGHIKLMNPQRSTVWY' and list(offset)==list(range(1,L+1)) and np.allclose(1/bw,w,rtol=1e-6,atol=1e-8) and abs(params[4]-sum(w))<1e-4 and abs(params[1]-0.01)<1e-8 and abs(params[2]-0.21*L)<1e-4)
    step=m['steps']['dca_'+str(m['plmc']['iterations_cap'])]
    log=(RUN/f'logs/plmc_{m["plmc"]["iterations_cap"]}.log').read_text()
    actual_iterations=max(int(x) for x in re.findall(r'^(\d+)\t',log,flags=re.MULTILINE))
    check('real_execution_and_optimizer_status',step['exit_code']==0 and m['plmc']['optimizer_status'] in log and actual_iterations<=iteration_cap==m['plmc']['iterations_cap'] and m['plmc']['optimizer_converged']==False and m['plmc']['optimization_review_required']==True)
    merged=mip.merge(dc,on=['model_i','model_j'],validate='one_to_one')
    eligible=merged[(abs(merged.ref_i-merged.ref_j)>=6)&merged.model_i.isin(variable)&merged.model_j.isin(variable)]
    ranked=pd.read_csv(RUN/'results/compare/ranked_comparison.csv')
    check('same_eligible_comparison_pair_space',len(ranked)==len(eligible) and set(zip(ranked.model_i,ranked.model_j))==set(zip(eligible.model_i,eligible.model_j)))
    joined=ranked.merge(eligible,on=['model_i','model_j'],suffixes=('_saved','_expected'),validate='one_to_one')
    check('comparison_score_and_reference_values',all(np.allclose(joined[c+'_saved'],joined[c+'_expected'],rtol=0,atol=1e-12) for c in ['MIp','CN','ref_i','ref_j']))
    ra=eligible.sort_values('MIp',ascending=False,kind='stable');rb=eligible.sort_values('CN',ascending=False,kind='stable')
    pairrank={method:{(int(r.model_i),int(r.model_j)):i for i,r in enumerate(df.itertuples(),1)} for method,df in [('mip',ra),('dca',rb)]}
    check('all_comparison_ranks',all(r.MIp_rank==pairrank['mip'][(r.model_i,r.model_j)] and r.DCA_rank==pairrank['dca'][(r.model_i,r.model_j)] for r in ranked.itertuples()))
    overlap={}
    for k in [20,50,100]:
        akeys=set(zip(ra.head(k).model_i,ra.head(k).model_j));bkeys=set(zip(rb.head(k).model_i,rb.head(k).model_j));overlap[k]=len(akeys&bkeys)
        saved=pd.read_csv(RUN/f'results/compare/intersection_top{k}.csv')
        check(f'top{k}_intersection',set(zip(saved.model_i,saved.model_j))==akeys&bkeys)
    # Reconstruct coordinates independently from CIF, including entity/author/letter checks.
    cif=MMCIF2Dict(str(RUN/'input/source/9VGM.cif'));coords={}
    mapping=pd.read_csv(RUN/'results/structure/9VGM_A_reference_mapping.csv').set_index('ref_position')
    identity=json.loads((RUN/'results/structure/entity_identity.json').read_text())
    check('structure_entity_exact_mapping',identity['exact_mapped_positions']==384 and identity['sequence_mismatches_in_mapped_core']==0 and all(mapping.loc[p,'entity_aa']==ref[p-1] and int(mapping.loc[p,'entity_position'])==p-17 for p in range(22,406)))
    pool={}
    for k,ch in enumerate(cif['_atom_site.label_asym_id']):
        if ch!='A' or cif['_atom_site.group_PDB'][k]!='ATOM' or cif['_atom_site.pdbx_PDB_model_num'][k]!='1' or cif['_atom_site.type_symbol'][k] in ['H','D']:continue
        n=int(cif['_atom_site.label_seq_id'][k]);p=n+17
        if not 22<=p<=405:continue
        assert cif['_atom_site.label_entity_id'][k]=='1' and seq1(cif['_atom_site.label_comp_id'][k])==ref[p-1]
        assert int(cif['_atom_site.auth_seq_id'][k])==int(mapping.loc[p,'author_number']) and cif['_atom_site.auth_asym_id'][k]=='A'
        occ=float(cif['_atom_site.occupancy'][k]);alt=cif['_atom_site.label_alt_id'][k]
        if occ<=0:continue
        key=(p,cif['_atom_site.label_atom_id'][k]);xyz=[float(cif['_atom_site.Cartn_'+axis][k]) for axis in 'xyz']
        if key not in pool or (-occ,alt)<pool[key][0]:pool[key]=((-occ,alt),xyz)
    for (p,name),(_,xyz) in pool.items():coords.setdefault(p,[]).append(xyz)
    check('structure_missing_coordinates_explicit',len(mapping)==405 and all(int(mapping.loc[p,'coordinate_available'])==int(p in coords) for p in range(1,406)))
    contacts=[]
    for method,rankframe in [('mip',ra),('dca',rb)]:
        saved=pd.read_csv(RUN/f'results/structure/9VGM_A_{method}_top50_contacts.csv')
        check(method+'_structure_same_top50',list(zip(saved.ref_i,saved.ref_j))==list(zip(rankframe.head(50).ref_i,rankframe.head(50).ref_j)))
        for r in saved.itertuples():
            if r.ref_i in coords and r.ref_j in coords:
                distance=min(float(np.linalg.norm(np.array(x)-np.array(y))) for x in coords[r.ref_i] for y in coords[r.ref_j])
                assert abs(distance-r.distance_A)<1e-8 and r.contact_le5A==int(distance<=5) and r.evaluable==1
            else:assert pd.isna(r.distance_A) and r.evaluable==0
        for k in [20,50]:
            top=saved.head(k);contacts.append(dict(method=method,top_k=k,contacts=int((top.distance_A<=5).sum()),evaluable=int(top.evaluable.sum())))
    check('all_structure_distances_independently_recomputed',True)
    savedsummary=pd.read_csv(RUN/'results/structure/contact_summary.csv')
    check('contact_denominators',all(len(savedsummary[(savedsummary.method==r['method'])&(savedsummary.top_k==r['top_k'])&(savedsummary.contacts==r['contacts'])&(savedsummary.evaluable==r['evaluable'])&(savedsummary.total==r['top_k'])])==1 for r in contacts))
    fixed=pd.read_csv(RUN/'results/compare/fixed_site_review.csv').set_index('ref_position')
    check('nine_check_sites_complete',set(fixed.index)=={107,176,248,254,277,283,286,319,354})
    for p,row in fixed.iterrows():
        assert row.ref_aa==ref[p-1]
        for method,df in [('mip',ra),('dca',rb)]:
            rows=df[(df.ref_i==p)|(df.ref_j==p)]
            if len(rows):
                first=rows.iloc[0];i,j=int(first.model_i),int(first.model_j)
                assert row[method+'_best_pair_rank']==pairrank[method][(i,j)]
                assert row[method+'_partner']==int(first.ref_j if first.ref_i==p else first.ref_i)
            else:assert pd.isna(row[method+'_best_pair_rank'])
    check('fixed_site_ranks_invariant_and_masked_NA',fixed.loc[176,'status']=='excluded_alignment_uncertainty' and all(fixed.loc[p,'is_variable']==0 for p in [283,286,354]))
    for name,step in m['steps'].items():
        for path,value in step.get('output_hashes',{}).items():check('step_output_hash_'+path,sha(RUN/path)==value)
    for basename in ['figure1_top20_comparison','figure2_score_relationship','figure3_structure_contacts']:
        check(basename+'_exists',all((RUN/f'results/figures/{basename}.{ext}').stat().st_size>1000 for ext in ['png','svg']))
    if (RUN/'frozen_sha256.tsv').exists():
        with (RUN/'frozen_sha256.tsv').open() as f:
            rows=list(csv.DictReader(f,delimiter='\t'))
        listed={r['path'] for r in rows};actual={str(p.relative_to(RUN)) for p in RUN.rglob('*') if p.is_file() and p.name!='frozen_sha256.tsv' and '__pycache__' not in p.parts}
        check('frozen_inventory_complete',listed==actual)
        check('frozen_all_hashes',all(sha(RUN/r['path'])==r['sha256'] and (RUN/r['path']).stat().st_size==int(r['bytes']) for r in rows))
    report=dict(status='PASS',validated_utc=datetime.now(timezone.utc).isoformat(),checks=checks,check_count=len(checks),
      N=N,L=L,Neff=float(sum(expected_weights)),pair_count=len(expected_pairs),eligible_pairs=len(eligible),
      spearman_rho=float(spearmanr(eligible.MIp,eligible.CN)[0]),top_overlap=overlap,
      optimizer_status=m['plmc']['optimizer_status'],optimizer_converged=m['plmc']['optimizer_converged'],
      actual_optimizer_iterations=actual_iterations,plmc_binary_header=dict(L=bl,q=bq,N=bn,invalid=invalid,iteration_cap=iteration_cap,Neff=params[4],stored_weights='inverse input weights at default scale 1'),
      structure_contacts=contacts,limits=['functional specificity HOLD','optimizer did not confirm convergence','stable only across tested alignments','single structure single chain contact description'])
    if args.write:(RUN/'validation.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))

if __name__=='__main__':main()
