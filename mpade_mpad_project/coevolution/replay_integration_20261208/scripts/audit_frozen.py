"""Independent full-MSA weighting, all-pair MI replay, and frozen/replay audit."""
import hashlib
import json
import math
from collections import Counter
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

RUN=Path(__file__).resolve().parents[1]
REPO=RUN.parents[2]
F=REPO/'mpade_mpad_project/coevolution/round1_freeze_20261204'
OUT=RUN/'results/audit'
ABC='-ACDEFGHIKLMNPQRSTVWY'


def fasta(path):
    result={}
    for line in path.read_text().splitlines():
        if line.startswith('>'):
            key=line[1:].split()[0];assert key not in result;result[key]=''
        elif line.strip():result[key]+=line.strip()
    return result


def audit_cohort(name,root=F):
    source=root/name/'analysis';model=fasta(source/'model.faa')
    names=list(model);a=np.array([list(s) for s in model.values()])
    N,L=a.shape;assert len(set(model.values()))==N and set(a.flat)<=set(ABC)
    assert (10*(a!='-').sum(axis=1)>=7*L).all() and (10*(a!='-').sum(axis=0)>=7*N).all()
    columns=pd.read_csv(source/'columns.tsv',sep='\t')
    assert list(columns.fusion_position)==list(range(52,502))
    kept=columns[columns.status=='kept'];assert len(kept)==L
    positions=kept.fusion_position.to_numpy(dtype=int)
    full=fasta(root/name/'reference.faa')['DAA35181.1']
    assert model['MpaD_core_52_501']==''.join(full[p-1] for p in positions)
    aligned=fasta(source/'aligned.faa')
    for n,s in model.items():
        projected=''.join(aligned[n][int(c)-1] for c in kept.msa_column)
        projected=''.join(c if c in ABC else '-' for c in projected)
        assert s==projected
    for pos,aa in {364:'E',367:'R',449:'C'}.items():
        j=list(positions).index(pos);assert (a[:,j]==aa).all()
    counts=[]
    valid=a!='-'
    for row in a:
        shared=(valid&(row!='-')).sum(axis=1)
        identical=((a==row)&valid&(row!='-')).sum(axis=1)
        counts.append(int(((10*shared>=7*L)&(5*identical>=4*shared)).sum()))
    w=1/np.array(counts,dtype=float);neff=math.fsum(w)
    supplied=pd.read_csv(source/'weights.tsv',sep='\t')
    assert list(supplied.id)==names and np.array_equal(supplied.neighbors,counts)
    assert np.allclose(supplied.weight,w,rtol=0,atol=1e-15)
    decision=json.loads((source/'decision.json').read_text())
    assert decision['N']==N and decision['L']==L and abs(neff-decision['Neff'])<1e-12
    assert decision['decision']==('GO' if N>=2 and L>=315 and neff/L>=.3 else 'HOLD')
    candidates=pd.read_csv(source/'candidates.tsv',sep='\t').set_index('accession')
    architecture=Counter(candidates.loc[n,'architecture'] for n in names if n!='MpaD_core_52_501')
    assert dict(architecture)==decision['final_architecture_counts']
    result=dict(N=N,L=L,Neff=neff,Neff_over_L=neff/L,decision=decision['decision'],
                architecture_counts=dict(architecture),all_neighbors_weights_projection_anchors_verified=True)
    return result,a,w,positions


def main():
    OUT.mkdir(parents=True,exist_ok=True)
    n=0
    for line in (F/'SHA256SUMS').read_text().splitlines():
        expected,name=line.split(maxsplit=1)
        assert hashlib.sha256((F/name).read_bytes()).hexdigest()==expected,name;n+=1
    reviewed,_,_,_=audit_cohort('reviewed_union')
    refseq,_,_,_=audit_cohort('round1_refseq_completed_20261204',F.parent)
    bg,a,w,positions=audit_cohort('fungal_p450_background')
    external=np.loadtxt(RUN/'input/mpad_replay/replay_scores/external_weights.txt')
    assert np.allclose(w,external,rtol=0,atol=1e-15)
    codes=np.array([[ABC.index(c) for c in row] for row in a],dtype=np.int16)
    probabilities=w/w.sum();L=bg['L']
    singles=np.array([np.bincount(codes[:,j],weights=probabilities,minlength=21) for j in range(L)])
    mi=np.zeros((L,L),dtype=float)
    for i in range(L):
        for j in range(i+1,L):
            joint=np.bincount(21*codes[:,i]+codes[:,j],weights=probabilities,minlength=441).reshape(21,21)
            independent=singles[i,:,None]*singles[j,None,:]
            nonzero=joint>0
            mi[i,j]=mi[j,i]=np.sum(joint[nonzero]*np.log(joint[nonzero]/independent[nonzero]))
    means=mi.sum(axis=1)/(L-1);apc=np.outer(means,means)/means.mean()
    frozen=pd.read_csv(F/'background_scores/mip_allpairs.csv')
    ii=frozen.model_i.to_numpy(dtype=int)-1;jj=frozen.model_j.to_numpy(dtype=int)-1
    errors=dict(raw_MI=float(np.max(np.abs(mi[ii,jj]-frozen.MI_raw))),
                APC=float(np.max(np.abs(apc[ii,jj]-frozen.APC))),
                MIp=float(np.max(np.abs(mi[ii,jj]-apc[ii,jj]-frozen.MIp))))
    assert max(errors.values())<2e-9
    replay=pd.read_csv(RUN/'input/mpad_replay/replay_scores/mip_allpairs.csv')
    assert np.array_equal(frozen[['model_i','model_j','ref_i','ref_j']],replay[['model_i','model_j','ref_i','ref_j']])
    assert np.array_equal(frozen.MIp,replay.MIp)
    def dca(path):
        return pd.read_csv(path,sep=r'\s+',header=None,names=['i','aa_i','j','aa_j','FN','CN'])
    old=dca(F/'background_scores/dca_100/couplings.txt')
    new=dca(RUN/'input/mpad_replay/replay_scores/dca_100/couplings.txt')
    assert len(old)==len(new)==L*(L-1)//2 and np.array_equal(old[['i','j','aa_i','aa_j']],new[['i','j','aa_i','aa_j']])
    delta=float(np.max(np.abs(old.CN-new.CN)));assert abs(delta-5.2e-5)<1e-12
    ranked=pd.read_csv(F/'background_scores/comparison/ranked_comparison.csv')
    keys=['model_i','model_j'];assert not ranked.duplicated(keys).any()
    merged=frozen.merge(old.rename(columns={'i':'model_i','j':'model_j'})[keys+['CN']],on=keys,validate='one_to_one')
    variable={j+1 for j in range(L) if len(set(a[:,j])-{'-'})>1}
    pool=merged[(merged.ref_j-merged.ref_i>=6)&merged.model_i.isin(variable)&merged.model_j.isin(variable)].copy()
    pool['MIp_rank']=pool.MIp.rank(method='first',ascending=False).astype(int)
    pool['DCA_rank']=pool.CN.rank(method='first',ascending=False).astype(int)
    check=pool.merge(ranked,on=keys,suffixes=('_ours','_stored'),validate='one_to_one')
    assert len(check)==len(pool)==88080
    for col in ['ref_i','ref_j','MIp','CN','MIp_rank','DCA_rank']:
        assert np.array_equal(check[col+'_ours'],check[col+'_stored']),col
    overlap={k:int(((pool.MIp_rank<=k)&(pool.DCA_rank<=k)).sum()) for k in [20,50,100]}
    rho=float(spearmanr(pool.MIp,pool.CN).statistic)
    assert overlap=={20:5,50:12,100:29} and abs(rho-.6659394224694003)<1e-12
    pool.sort_values('MIp_rank').to_csv(OUT/'frozen_ranked_verified.csv',index=False)
    pd.DataFrame(dict(model_i=ii+1,model_j=jj+1,ref_i=positions[ii],ref_j=positions[jj],
                      MI_raw=mi[ii,jj],APC=apc[ii,jj],MIp=mi[ii,jj]-apc[ii,jj])).to_csv(OUT/'independent_mip_allpairs.csv',index=False)
    result=dict(status='PASS',frozen_hashes_verified=n,cohorts={'refseq_default':refseq,'reviewed_union':reviewed,'fungal_p450_background':bg},
                independently_recomputed_MI_pairs=len(frozen),MSA_MI_max_error_vs_rounded_frozen=errors,
                frozen_replay_global_max_abs_MIp=0.0,frozen_replay_global_max_abs_CN=delta,
                frozen_eligible_pairs=len(pool),frozen_Spearman_rho=rho,frozen_topK_overlap=overlap,
                scope='broad fungal P450 background scores; MpaD evidence-limited cohort remains HOLD')
    (OUT/'frozen_validation.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
