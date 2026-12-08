"""Independently verify supplied scores, APC, stable ranks and replay consensus.

Does not infer weighted frequencies without the absent frozen MSA. Report-only
claims from replay_check.json remain explicitly separate from verified values.
"""
import hashlib
import json
import math
import re
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

RUN=Path(__file__).resolve().parents[1]
SOURCE=RUN/'input/mpad_replay'
SCORES=SOURCE/'replay_scores'
OUT=RUN/'results/audit'


def main():
    OUT.mkdir(parents=True,exist_ok=True)
    hashes={}
    for line in (SOURCE/'SHA256SUMS').read_text().splitlines():
        expected,name=line.split(maxsplit=1)
        actual=hashlib.sha256((SOURCE/name).read_bytes()).hexdigest()
        assert actual==expected,name
        hashes[name]=actual
    mapping=pd.read_csv(SCORES/'position_map.csv')
    assert list(mapping.model_position)==list(range(1,len(mapping)+1))
    positions=mapping.ref_position.to_numpy(dtype=int)
    assert np.all(np.diff(positions)>0) and positions.min()>=52 and positions.max()<=501
    L=len(mapping);expected=L*(L-1)//2
    mip=pd.read_csv(SCORES/'mip_allpairs.csv')
    assert len(mip)==expected and not mip.duplicated(['model_i','model_j']).any()
    assert np.isfinite(mip[['MI_raw','APC','MIp']].values).all()
    assert (mip.model_i<mip.model_j).all()
    assert np.array_equal(mip.ref_i,positions[mip.model_i.to_numpy()-1])
    assert np.array_equal(mip.ref_j,positions[mip.model_j.to_numpy()-1])
    mi=np.zeros((L,L))
    ii=mip.model_i.to_numpy(dtype=int)-1;jj=mip.model_j.to_numpy(dtype=int)-1
    mi[ii,jj]=mip.MI_raw;mi[jj,ii]=mip.MI_raw
    means=mi.sum(axis=1)/(L-1)
    apc=np.outer(means,means)/means.mean()
    apc_error=float(np.max(np.abs(apc[ii,jj]-mip.APC)))
    mip_error=float(np.max(np.abs(mip.MI_raw-mip.APC-mip.MIp)))
    assert apc_error<2e-9 and mip_error<2e-9
    dca=pd.read_csv(SCORES/'dca_100/couplings.txt',sep=r'\s+',header=None,
                    names=['model_i','aa_i','model_j','aa_j','FN','CN'])
    assert len(dca)==expected and not dca.duplicated(['model_i','model_j']).any()
    assert np.isfinite(dca[['FN','CN']]).all().all()
    assert (dca.model_i<dca.model_j).all()
    ref=''.join((RUN.parents[1]/'data/raw/ncbi/DAA35181.1_MpaDE_fusion_Penicillium_brevicompactum.fasta').read_text().splitlines()[1:])
    assert len(ref)==853
    for row in dca.itertuples():
        assert row.aa_i==ref[positions[row.model_i-1]-1]
        assert row.aa_j==ref[positions[row.model_j-1]-1]
    merged=mip.merge(dca[['model_i','model_j','CN']],on=['model_i','model_j'],validate='one_to_one',sort=False)
    assert len(merged)==expected
    qc=pd.read_csv(SCORES/'site_qc.csv')
    assert np.array_equal(qc.model_position,mapping.model_position)
    assert np.array_equal(qc.ref_position,mapping.ref_position)
    variable=set(qc.loc[qc.is_variable==1,'model_position'])
    eligible=merged[(merged.ref_j-merged.ref_i>=6)&merged.model_i.isin(variable)&merged.model_j.isin(variable)].copy()
    # Preserve original all-pair input order for ties, matching the frozen stable sorting convention.
    a=eligible.sort_values('MIp',ascending=False,kind='stable').copy()
    b=eligible.sort_values('CN',ascending=False,kind='stable').copy()
    a['MIp_rank']=np.arange(1,len(a)+1);b['DCA_rank']=np.arange(1,len(b)+1)
    ranked=a.drop(columns='CN').merge(b[['model_i','model_j','CN','DCA_rank']],on=['model_i','model_j'],validate='one_to_one',sort=False)
    rho=float(spearmanr(ranked.MIp,ranked.CN).statistic)
    supplied=pd.read_csv(SCORES/'comparison/ranked_comparison.csv')
    joined=ranked.merge(supplied,on=['model_i','model_j'],suffixes=('_ours','_supplied'),validate='one_to_one')
    assert len(joined)==len(ranked)
    for col in ['ref_i','ref_j','MIp','CN','MIp_rank','DCA_rank']:
        assert np.array_equal(joined[col+'_ours'],joined[col+'_supplied']),col
    overlaps={}
    for k in [20,50,100]:
        common=ranked[(ranked.MIp_rank<=k)&(ranked.DCA_rank<=k)].copy()
        claimed=pd.read_csv(SCORES/f'comparison/intersection_top{k}.csv')
        assert set(zip(common.model_i,common.model_j))==set(zip(claimed.model_i,claimed.model_j))
        overlaps[k]=len(common)
        common.to_csv(OUT/f'recomputed_intersection_top{k}.csv',index=False)
    frozen=pd.read_csv(SOURCE/'frozen_Top50_shared.tsv',sep='\t',encoding='utf-8-sig')
    assert len(frozen)==12 and not frozen.duplicated(['model_i','model_j']).any()
    top50=ranked[(ranked.MIp_rank<=50)&(ranked.DCA_rank<=50)]
    assert set(zip(frozen.model_i,frozen.model_j))==set(zip(top50.model_i,top50.model_j))
    consensus=frozen.merge(ranked,on=['model_i','model_j'],suffixes=('_frozen','_recomputed'),validate='one_to_one')
    for col in ['ref_i','ref_j']:
        assert np.array_equal(consensus[col+'_frozen'],consensus[col+'_recomputed'])
    assert np.array_equal(consensus.replay_MIp_rank,consensus.MIp_rank_recomputed)
    assert np.array_equal(consensus.replay_DCA_rank,consensus.DCA_rank_recomputed)
    assert np.max(np.abs(consensus.MIp_frozen-consensus.MIp_recomputed))<1e-12
    assert (frozen.contact_le5A==(frozen.min_heavy_A<=5).astype(int)).all()
    weights=np.loadtxt(SCORES/'external_weights.txt')
    assert weights.shape==(480,) and np.isfinite(weights).all() and (weights>0).all() and (weights<=1).all()
    neff=math.fsum(weights)
    reported=json.loads((SOURCE/'replay_check.json').read_text())
    assert math.isclose(neff,reported['Neff'],abs_tol=1e-10)
    log=(SCORES/'dca_100/optimizer.log').read_text()
    iterations=[int(x) for x in re.findall(r'^(\d+)\s+[\d.]+\s',log,re.M)]
    assert iterations==list(range(1,84)) and 'Weights loaded successfully' in log
    assert '480 valid sequences' in log and '437 sites' in log
    status=json.loads((SCORES/'dca_100/status.json').read_text())
    assert status['actual_iterations']==max(iterations)==83
    assert status['status']=='ROUNDING_ERROR' and status['lambda_h']==.01 and status['lambda_e']==91.77
    assert overlaps=={20:5,50:12,100:29} and abs(rho-reported['replay']['rho'])<1e-12
    ranked.to_csv(OUT/'recomputed_ranked_comparison.csv',index=False)
    consensus.to_csv(OUT/'frozen_replay_consensus_audit.csv',index=False)
    result=dict(status='PASS',source_hashes_verified=len(hashes),N_weights=len(weights),L=L,Neff=neff,Neff_over_L=neff/L,
        all_pairs=expected,eligible_pairs=len(eligible),Spearman_rho=rho,overlaps=overlaps,
        APC_max_absolute_error=apc_error,MIp_arithmetic_max_absolute_error=mip_error,
        frozen_consensus_preserved=len(consensus),frozen_consensus_reported_contacts=int(frozen.contact_le5A.sum()),
        frozen_consensus_CN_max_delta=float(np.max(np.abs(consensus.CN_frozen-consensus.CN_recomputed))),
        optimizer_status=status['status'],actual_iterations=83,optimizer_converged=False,
        independently_verified=['archive hashes','unique complete pair keys','finite scores','reference coordinates and residue letters',
            'off-diagonal APC formula from raw MI matrix','same eligible pair space','stable score rankings and TopK intersections',
            'external weight count and sum','optimizer log and status','all 12 supplied frozen consensus keys and replay ranks'],
        not_independently_verified=['MI weighted empirical frequencies without frozen MSA',
            'neighbor graph and per-sequence weighting without frozen MSA',
            'full frozen-versus-replay MIp/CN maximum differences without full frozen scores',
            'frozen 480-sequence membership and metadata without frozen bundle'],
        source_claims_only=dict(frozen_summary=reported['archive'],old_optimizer=reported['old_optimizer'],
            global_max_abs_MIp=reported['max_abs_MIp'],global_max_abs_CN=reported['max_abs_CN']))
    (OUT/'validation.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k not in ['source_claims_only','independently_verified']},indent=2))


if __name__=='__main__':
    main()
