"""Four frozen score baselines, independent TopK geometry, MpaD matched null."""
import hashlib
import json
from collections import Counter,defaultdict
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import spearmanr
from structure_utils import read_structures,minimum_distance,write_ca

RUN=Path(__file__).resolve().parents[1];REPO=RUN.parents[2]
F=REPO/'mpade_mpad_project/coevolution/round1_freeze_20261204'
OUT=RUN/'results/structure'


def rank_table(frame):
    frame=frame.sort_values(['model_i','model_j'],kind='stable').copy()
    frame['MIp_rank']=frame.MIp.rank(method='first',ascending=False).astype(int)
    frame['DCA_rank']=frame.CN.rank(method='first',ascending=False).astype(int)
    return frame.sort_values('MIp_rank',kind='stable')


def load_scores():
    t=REPO/'tami_project/coevolution/round2/TamI_round2_supplemental_search_v1/07_coevolution'
    a=pd.read_csv(t/'MIp_pairs.csv').rename(columns={'reference_i':'ref_i','reference_j':'ref_j','mip':'MIp'})
    b=pd.read_csv(t/'dca/DCA_pairs.csv').rename(columns={'cn':'CN'})
    a=a[a.eligible_nonlocal_variable==1]
    data={'TamI':rank_table(a.merge(b[['model_i','model_j','CN']],on=['model_i','model_j'],validate='one_to_one'))}
    paths={'TxtC':REPO/'txtc_project/coevolution/round1_expanded_20261110/10_official_method/results/compare/ranked_comparison.csv',
           'RosC':REPO/'rosc_project/coevolution/round1_scoring_freeze_20261127/results/compare/ranked_comparison.csv',
           'MpaD':F/'background_scores/comparison/ranked_comparison.csv'}
    for name,path in paths.items():
        stored=pd.read_csv(path);recomputed=rank_table(stored)
        for col in ['MIp_rank','DCA_rank']:
            x=stored.merge(recomputed,on=['model_i','model_j'],suffixes=('_stored','_new'),validate='one_to_one')
            assert np.array_equal(x[col+'_stored'],x[col+'_new']),(name,col)
        data[name]=recomputed
    return data,[t/'MIp_pairs.csv',t/'dca/DCA_pairs.csv']+list(paths.values())


def main():
    OUT.mkdir(parents=True,exist_ok=True)
    data,scorepaths=load_scores();structures=read_structures(REPO,F)
    metadata={
      'TamI':dict(N=457,L=401,Neff=190.19749270403068,scope='expanded P450 candidates; TamI orthology unconfirmed',
                  MI_gap_policy='pairwise delete missing',weight_identity='jointly observed sites, shared>=0.70L',lambda_e=76.,optimizer='MINIMUMSTEP',reference='ADC79647.1 / D3Y1J3'),
      'TxtC':dict(N=3860,L=361,Neff=2358.643820881473,scope='broad bacterial P450; TxtC/TxtE scope uncurated',
                  MI_gap_policy='21-state including gap',weight_identity='identical non-gap / all L model columns',lambda_e=75.81,optimizer='MAXIMUMITERATION',reference='Q8VS75'),
      'RosC':dict(N=250,L=313,Neff=118.60889614771195,scope='RosC-reference selected pool including TylI-similar candidates',
                  MI_gap_policy='21-state including gap',weight_identity='jointly observed sites, shared>=0.70L',lambda_e=65.73,optimizer='ROUNDING_ERROR',reference='BAM35932.1'),
      'MpaD':dict(N=480,L=437,Neff=191.99290283012127,scope='MpaD-reference broad fungal P450 core, fusion coordinates 52-501',
                  MI_gap_policy='21-state including gap',weight_identity='jointly observed sites, shared>=0.70L',lambda_e=91.77,optimizer='MINIMUMSTEP',reference='DAA35181.1 / I7LRH3')}
    contacts=[];consensus=[];summaries=[];cache={}
    for system,table in data.items():
        r=structures[system]['residues'];cache[system]={}
        shared=table[(table.MIp_rank<=50)&(table.DCA_rank<=50)]
        for selection,chosen in [('MIp',table.sort_values('MIp_rank').head(100)),('DCA',table.sort_values('DCA_rank').head(100))]:
            for row in chosen.itertuples():
                pair=(int(row.ref_i),int(row.ref_j))
                if pair not in cache[system]:
                    if all(p in r for p in pair):
                        distance,atom_i,atom_j=minimum_distance(r[pair[0]],r[pair[1]])
                        values=dict(evaluable=1,min_heavy_A=distance,contact_le5A=int(distance<=5.),atom_i=atom_i,atom_j=atom_j,
                                    aa_i=r[pair[0]]['aa'],aa_j=r[pair[1]]['aa'])
                        if system=='MpaD':values.update(pLDDT_i=r[pair[0]]['bfactor']['CA'],pLDDT_j=r[pair[1]]['bfactor']['CA'])
                    else:values=dict(evaluable=0,min_heavy_A=np.nan,contact_le5A=np.nan,atom_i='',atom_j='',aa_i='',aa_j='')
                    cache[system][pair]=values
                contacts.append(dict(system=system,method=selection,rank=int(getattr(row,selection+'_rank')),
                    ref_i=pair[0],ref_j=pair[1],structure=structures[system]['label'],
                    structure_type=structures[system]['structure_type'],**cache[system][pair]))
        for row in shared.itertuples():
            pair=(int(row.ref_i),int(row.ref_j));values=cache[system][pair]
            consensus.append(dict(system=system,reference=metadata[system]['reference'],model_i=row.model_i,model_j=row.model_j,
                ref_i=pair[0],ref_j=pair[1],MIp=row.MIp,MIp_rank=row.MIp_rank,CN=row.CN,DCA_rank=row.DCA_rank,
                structure=structures[system]['label'],structure_type=structures[system]['structure_type'],**values))
        m=metadata[system]
        summaries.append(dict(system=system,**m,Neff_over_L=m['Neff']/m['L'],all_pairs=m['L']*(m['L']-1)//2,
            eligible_pairs=len(table),Spearman_rho=float(spearmanr(table.MIp,table.CN).statistic),
            **{f'Top{k}_intersection':int(((table.MIp_rank<=k)&(table.DCA_rank<=k)).sum()) for k in [20,50,100]},
            structure=structures[system]['label'],structure_type=structures[system]['structure_type'],
            DCA_convergence_confirmed=False,lambda_h=.01))
        write_ca(OUT/(system+'_CA.pdb'),r,52 if system=='MpaD' else 1,501 if system=='MpaD' else 9999)
    contact=pd.DataFrame(contacts);common=pd.DataFrame(consensus)
    contact.to_csv(OUT/'four_system_top100_geometry.csv',index=False)
    common.to_csv(OUT/'four_system_consensus_top50.csv',index=False)
    mpad=common[common.system=='MpaD'].copy()
    supplied=pd.read_csv(RUN/'input/mpad_replay/frozen_Top50_shared.tsv',sep='\t',encoding='utf-8-sig')
    test=mpad.merge(supplied,on=['ref_i','ref_j'],suffixes=('_ours','_supplied'),validate='one_to_one')
    assert len(test)==12 and np.max(np.abs(test.min_heavy_A_ours-test.min_heavy_A_supplied))<5.1e-5
    assert np.array_equal(test.contact_le5A_ours,test.contact_le5A_supplied)
    assert np.array_equal(test.pLDDT_i_ours,test.pLDDT_i_supplied) and np.array_equal(test.pLDDT_j_ours,test.pLDDT_j_supplied)
    mpad.to_csv(OUT/'MpaD_consensus12_verified.tsv',sep='\t',index=False)
    old=pd.read_csv(F/'background_structure/top100_contact_validation.tsv',sep='\t').replace({'method':{'CN':'DCA'}})
    test=contact[contact.system=='MpaD'].merge(old,on=['method','rank','ref_i','ref_j'],suffixes=('_new','_old'),validate='one_to_one')
    assert len(test)==200 and np.max(np.abs(test.min_heavy_A_new-test.min_heavy_A_old))<5.1e-5
    summary=[]
    for system in data:
        groups={method:contact[(contact.system==system)&(contact.method==method)] for method in ['MIp','DCA']}
        for method,group in groups.items():
            for k in [20,50,100]:
                sub=group[group['rank']<=k];ev=int(sub.evaluable.sum());n=int(sub.contact_le5A.sum())
                summary.append(dict(system=system,selection=f'{method}_top{k}',total=k,evaluable=ev,contacts=n,fraction=n/ev if ev else np.nan))
        sub=common[common.system==system];ev=int(sub.evaluable.sum());n=int(sub.contact_le5A.sum())
        summary.append(dict(system=system,selection='consensus_top50',total=len(sub),evaluable=ev,contacts=n,fraction=n/ev if ev else np.nan))
    pd.DataFrame(summary).to_csv(OUT/'four_system_contact_summary.csv',index=False)
    pd.DataFrame(summaries).to_csv(RUN/'results/four_system_summary.csv',index=False)
    # Fast contact set from all core heavy atoms, then intersect with the actual eligible score pool.
    residues=structures['MpaD']['residues'];pool=data['MpaD']
    positions=sorted(set(pool.ref_i)|set(pool.ref_j));xyz=[];labels=[]
    for p in positions:
        xyz.extend(residues[p]['atoms'].values());labels.extend([p]*len(residues[p]['atoms']))
    close=cKDTree(np.array(xyz)).query_pairs(5.,output_type='ndarray')
    touching={tuple(sorted((labels[i],labels[j]))) for i,j in close if labels[i]!=labels[j]}
    flags=np.array([(int(i),int(j)) in touching for i,j in zip(pool.ref_i,pool.ref_j)])
    assert int(flags.sum())==852
    gaps=(pool.ref_j-pool.ref_i).to_numpy(dtype=int)
    rng=np.random.default_rng(20261208);null=[];strata=[]
    groups={f'{method}_top50':pool.sort_values(method+'_rank').head(50) for method in ['MIp','DCA']}
    groups['consensus_top50']=pool[(pool.MIp_rank<=50)&(pool.DCA_rank<=50)]
    for name,selected in groups.items():
        counts=Counter((selected.ref_j-selected.ref_i).astype(int));simulation=np.zeros(10000,dtype=int);expectation=0.
        for gap,n in sorted(counts.items()):
            in_bin=gaps==gap;total=int(in_bin.sum());good=int(flags[in_bin].sum());assert n<=total
            simulation+=rng.hypergeometric(good,total-good,n,size=10000)
            expectation+=n*good/total
            strata.append(dict(selection=name,separation=gap,pool_total=total,pool_contacts=good,selected_count=n))
        actual=sum((int(r.ref_i),int(r.ref_j)) in touching for r in selected.itertuples())
        null.append(dict(selection=name,total=len(selected),contacts=actual,contact_fraction=actual/len(selected),
            matched_null_expected_contacts=expectation,matched_null_expected_fraction=expectation/len(selected),
            enrichment=actual/expectation,random_q025=float(np.quantile(simulation,.025)),random_q975=float(np.quantile(simulation,.975)),
            monte_carlo_p_ge=(1+int((simulation>=actual).sum()))/10001))
    pd.DataFrame(null).to_csv(OUT/'MpaD_separation_matched_null.csv',index=False)
    pd.DataFrame(strata).to_csv(OUT/'MpaD_null_strata.csv',index=False)
    sourcepaths=scorepaths+[x['path'] for x in structures.values()]+[x['mapping_file'] for x in structures.values() if 'mapping_file' in x]
    pd.DataFrame([dict(path=p.relative_to(REPO).as_posix(),sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in sourcepaths]).to_csv(RUN/'results/comparison_input_provenance.csv',index=False)
    result=dict(status='PASS',four_system_consensus_pairs=len(common),MpaD_consensus=12,MpaD_consensus_contacts=int(mpad.contact_le5A.sum()),
        MpaD_all_eligible_contacts=int(flags.sum()),MpaD_all_eligible=len(pool),all_200_MpaD_top100_distances_match_frozen=True,
        AF_reference_sequence_exact=True,structure_policy='model 1 chain A; occupancy>0; heavy atoms; per atom highest occupancy then lexical altloc',
        null=dict(seed=20261208,replicates=10000,matching='exact reference sequence separation; without replacement in each stratum',
                  limitation='not a phylogeny-aware MSA null; does not match endpoint degree, amino-acid composition or pLDDT'),
        mixed_MI_estimators=True,mixed_weight_identity_denominators=True)
    afseq=''.join(residues[p]['aa'] for p in range(1,854));primary=''.join((F/'fungal_p450_background/reference.faa').read_text().splitlines()[1:])
    assert afseq==primary
    (OUT/'validation.json').write_text(json.dumps(result,indent=2)+'\n')
    print(pd.DataFrame(summaries)[['system','N','L','Neff_over_L','Spearman_rho','Top20_intersection','Top50_intersection','Top100_intersection']].to_string(index=False))
    print(pd.DataFrame(summary).query("selection.str.contains('top50')",engine='python').to_string(index=False))
    print(pd.DataFrame(null).to_string(index=False))


if __name__=='__main__':main()
