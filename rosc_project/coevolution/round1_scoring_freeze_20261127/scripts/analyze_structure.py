#!/usr/bin/env python3
"""Entity-aware RosC mapping, contact summaries, fixed-site review and three figures."""
import difflib
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd
from Bio import SeqIO
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.SeqUtils import seq1
from scipy.spatial.distance import cdist
from scipy.stats import spearmanr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

RUN=Path(__file__).resolve().parents[1]

def main():
    if (RUN/'frozen_sha256.tsv').exists(): raise SystemExit('Frozen run')
    out=RUN/'results/structure';figs=RUN/'results/figures'
    out.mkdir(exist_ok=True);figs.mkdir(exist_ok=True)
    cif=MMCIF2Dict(str(RUN/'input/source/9VGM.cif'))
    ref=str(next(SeqIO.parse(RUN/'input/source/RosC_reference.faa','fasta')).seq)
    def col(name): return cif[name]
    entities=[]
    for entity,seq,chains in zip(col('_entity_poly.entity_id'),col('_entity_poly.pdbx_seq_one_letter_code_can'),col('_entity_poly.pdbx_strand_id')):
        seq=''.join(seq.split())
        match=difflib.SequenceMatcher(None,ref,seq,autojunk=False).find_longest_match(0,len(ref),0,len(seq))
        if match.size/len(ref)>=0.9:
            core=ref[match.a:match.a+match.size]
            assert ref.count(core)==seq.count(core)==1
            assert match.a+match.size==len(ref) and match.b+match.size==len(seq)
            entities.append((entity,seq,chains,match))
    assert len(entities)==1,'RosC entity identity ambiguous'
    entity,eseq,chains,match=entities[0]
    assert 'A' in chains.split(',')
    # Chain A was predeclared. Do not select a chain by resulting contact yield.
    label_chain='A'
    indices={p+1:match.b+(p-match.a)+1 for p in range(match.a,match.a+match.size)}
    scheme={}
    for k,ch in enumerate(col('_pdbx_poly_seq_scheme.asym_id')):
        if ch!=label_chain:continue
        assert col('_pdbx_poly_seq_scheme.entity_id')[k]==entity
        n=int(col('_pdbx_poly_seq_scheme.seq_id')[k])
        scheme[n]={key:col('_pdbx_poly_seq_scheme.'+key)[k] for key in
                   ['mon_id','pdb_seq_num','auth_seq_num','pdb_strand_id','pdb_ins_code']}
        assert seq1(scheme[n]['mon_id'])==eseq[n-1]
    atoms={}; atom_rows=[]
    for k,ch in enumerate(col('_atom_site.label_asym_id')):
        if ch!=label_chain or col('_atom_site.group_PDB')[k]!='ATOM':continue
        if col('_atom_site.pdbx_PDB_model_num')[k]!='1':continue
        assert col('_atom_site.label_entity_id')[k]==entity
        if col('_atom_site.type_symbol')[k].upper() in ['H','D']:continue
        n=int(col('_atom_site.label_seq_id')[k]); aa=seq1(col('_atom_site.label_comp_id')[k])
        assert aa==eseq[n-1]
        author=col('_atom_site.auth_seq_id')[k];ins=col('_atom_site.pdbx_PDB_ins_code')[k]
        ins='' if ins in ['.','?'] else ins
        auth_chain=col('_atom_site.auth_asym_id')[k]
        assert author==scheme[n]['pdb_seq_num'] and auth_chain==scheme[n]['pdb_strand_id']
        occupancy=float(col('_atom_site.occupancy')[k])
        if occupancy<=0:continue
        name=col('_atom_site.label_atom_id')[k];alt=col('_atom_site.label_alt_id')[k]
        xyz=np.array([float(col('_atom_site.Cartn_'+axis)[k]) for axis in 'xyz'])
        # For each atom choose maximum occupancy then lexical altloc; record policy.
        record=(occupancy,alt,xyz,author,ins,auth_chain)
        key=(n,name)
        if key not in atoms or (-occupancy,alt)<(-atoms[key][0],atoms[key][1]):atoms[key]=record
    residue_atoms={};ca={};meta={}
    for (n,name),(occ,alt,xyz,author,ins,authchain) in atoms.items():
        residue_atoms.setdefault(n,[]).append(xyz);meta[n]=(author,ins,authchain)
        if name=='CA':ca[n]=xyz
    mapping=[];coords={};ref_ca={}
    for p,aa in enumerate(ref,1):
        n=indices.get(p)
        row=dict(ref_position=p,ref_aa=aa,entity_id=entity,label_chain=label_chain,
                 entity_position=n if n else '',entity_aa=eseq[n-1] if n else '',
                 author_chain=scheme[n]['pdb_strand_id'] if n else '',
                 author_number=scheme[n]['pdb_seq_num'] if n else '',insertion_code='',
                 coordinate_available=int(n in residue_atoms),CA_available=int(n in ca),heavy_atom_count=len(residue_atoms.get(n,[])),
                 mapping_status='exact_entity_match' if n else 'reference_N_terminus_not_in_construct')
        if n in meta:row['insertion_code']=meta[n][1]
        if n:
            assert aa==eseq[n-1]
            if n in residue_atoms:coords[p]=np.array(residue_atoms[n])
            if n in ca:ref_ca[p]=ca[n]
        mapping.append(row)
    pd.DataFrame(mapping).to_csv(out/'9VGM_A_reference_mapping.csv',index=False)
    entity_report=dict(pdb='9VGM',entity_id=entity,label_chain=label_chain,author_chain='A',
      reference_length=len(ref),entity_length=len(eseq),exact_mapped_positions=match.size,
      reference_mapped_start=match.a+1,entity_mapped_start=match.b+1,
      reference_unmapped_prefix=ref[:match.a],construct_prefix=eseq[:match.b],
      mapping_method='unique exact contiguous entity/reference match extending to both C termini; no alignment of observed-only residues',
      sequence_mismatches_in_mapped_core=0,coordinate_positions=len(coords),CA_positions=len(ref_ca),
      deposited_entity_mutation=cif.get('_entity.pdbx_mutation'),
      wild_type_basis='all mapped residues match BAM35932.1 exactly; construct terminal differences documented',
      altloc_policy='highest occupancy atom, then lexical altloc; model 1; ATOM heavy atoms with occupancy>0',
      reference_sequence=ref,entity_sequence=eseq,
      contact_rule='minimum intrachain heavy-atom distance <=5 Angstrom; missing coordinates NA',
      structure_sha256=hashlib.sha256((RUN/'input/source/9VGM.cif').read_bytes()).hexdigest())
    (out/'entity_identity.json').write_text(json.dumps(entity_report,indent=2)+'\n')
    ranks={m:pd.read_csv(RUN/f'results/compare/{m}_ranked.csv') for m in ['mip','dca']}
    summary=[];contacts={}
    for method,df in ranks.items():
        rows=[]
        for rank,row in enumerate(df.head(50).itertuples(),1):
            i,j=int(row.ref_i),int(row.ref_j)
            distance=float(cdist(coords[i],coords[j]).min()) if i in coords and j in coords else np.nan
            rows.append(dict(method=method,rank=rank,model_i=row.model_i,model_j=row.model_j,ref_i=i,ref_j=j,
              ref_aa_i=ref[i-1],ref_aa_j=ref[j-1],distance_A=distance,evaluable=int(np.isfinite(distance)),
              contact_le5A=int(distance<=5) if np.isfinite(distance) else '',
              missing_reason='' if np.isfinite(distance) else 'one_or_both_residues_missing_coordinates'))
        contact=pd.DataFrame(rows);contacts[method]=contact
        contact.to_csv(out/f'9VGM_A_{method}_top50_contacts.csv',index=False,na_rep='NA')
        for k in [20,50]:
            top=contact.head(k);evaluated=int(top.evaluable.sum());hit=int((top.distance_A<=5).sum())
            summary.append(dict(method=method,top_k=k,contacts=hit,evaluable=evaluated,total=k,
                                contact_fraction_evaluable=hit/evaluated if evaluated else None,evaluable_fraction=evaluated/k))
    pd.DataFrame(summary).to_csv(out/'contact_summary.csv',index=False)
    audit=pd.read_csv(RUN/'input/mask_audit.tsv',sep='\t').set_index('ref_position')
    site=pd.read_csv(RUN/'input/site_qc.csv').set_index('ref_position')
    mapframe=pd.DataFrame(mapping).set_index('ref_position')
    fixed=[]
    for p in [107,176,248,254,277,283,286,319,354]:
        row=dict(ref_position=p,ref_aa=ref[p-1],status=audit.loc[p,'status'],
          model_position=int(site.loc[p,'model_position']) if p in site.index else '',
          is_variable=int(site.loc[p,'is_variable']) if p in site.index else '',
          structure_status=mapframe.loc[p,'mapping_status'],coordinate_available=int(mapframe.loc[p,'coordinate_available']),
          author_chain=mapframe.loc[p,'author_chain'],author_number=mapframe.loc[p,'author_number'])
        for method,df in ranks.items():
            candidates=df[(df.ref_i==p)|(df.ref_j==p)]
            r=candidates.iloc[0] if len(candidates) else None
            row[f'{method}_best_pair_rank']=int(r['MIp_rank' if method=='mip' else 'DCA_rank']) if r is not None else ''
            row[f'{method}_partner']=int(r.ref_j if int(r.ref_i)==p else r.ref_i) if r is not None else ''
        row['interpretation']=('excluded_alignment_uncertainty; ranking NA' if p==176 else
          'invariant among non-gap amino acids; no eligible covariation rank; not evidence of unimportance' if p in site.index and not site.loc[p,'is_variable'] else
          'exploratory best eligible pair rank only; no functional validation')
        row['sensitivity_source']='input/source/site_mapping_sensitivity.tsv'
        fixed.append(row)
    pd.DataFrame(fixed).to_csv(RUN/'results/compare/fixed_site_review.csv',index=False,na_rep='NA')
    # Static scientific figures: preserve editable SVG plus PNG exports.
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':130})
    fig,axs=plt.subplots(1,2,figsize=(12,8),layout='constrained')
    sets=[set(zip(ranks[m].head(20).ref_i,ranks[m].head(20).ref_j)) for m in ['mip','dca']]
    common=sets[0]&sets[1]
    for ax,(method,df) in zip(axs,ranks.items()):
        top=df.head(20);score='MIp' if method=='mip' else 'CN'
        colors=['#287c8e' if (r.ref_i,r.ref_j) in common else '#b4c5d2' for r in top.itertuples()]
        ax.barh(range(20),top[score],color=colors)
        ax.set_yticks(range(20),[f'{int(r.ref_i)}–{int(r.ref_j)}' for r in top.itertuples()]);ax.invert_yaxis()
        ax.set_xlabel(score);ax.set_title(f'{method.upper()} Top20; reference residue pairs')
    fig.suptitle(f'RosC stable-core candidate pool | shared Top20 pairs: {len(common)}/20\nTeal = present in both Top20 lists')
    for ext in ['png','svg']:fig.savefig(figs/f'figure1_top20_comparison.{ext}')
    plt.close(fig)
    both=pd.read_csv(RUN/'results/compare/ranked_comparison.csv');rho,p=spearmanr(both.MIp,both.CN)
    fig,ax=plt.subplots(figsize=(7,5),layout='constrained')
    h=ax.hexbin(both.MIp,both.CN,gridsize=65,mincnt=1,bins='log',cmap='viridis')
    fig.colorbar(h,ax=ax,label='Pair count (log color scale)')
    ax.set(xlabel='MIp (21-state empirical MI minus APC)',ylabel='DCA CN (APC-corrected Frobenius norm)',
      title=f'Same eligible pair set: n={len(both):,}; Spearman ρ={rho:.3f}\nVariable amino-acid sites; reference separation ≥6')
    for ext in ['png','svg']:fig.savefig(figs/f'figure2_score_relationship.{ext}')
    plt.close(fig)
    fig=plt.figure(figsize=(12,6),layout='constrained')
    xyz_all=np.array(list(ref_ca.values()));center=xyz_all.mean(axis=0);radius=np.ptp(xyz_all,axis=0).max()/2
    for panel,method in enumerate(['mip','dca'],1):
        ax=fig.add_subplot(1,2,panel,projection='3d')
        segment=[];prev=None
        for p in sorted(ref_ca):
            if prev is not None and p!=prev+1:
                if segment:ax.plot(*np.array(segment).T,color='#aeb8c2',linewidth=1)
                segment=[]
            segment.append(ref_ca[p]);prev=p
        if segment:ax.plot(*np.array(segment).T,color='#aeb8c2',linewidth=1)
        for r in contacts[method].head(20).itertuples():
            if r.ref_i in ref_ca and r.ref_j in ref_ca:
                ax.plot(*np.array([ref_ca[r.ref_i],ref_ca[r.ref_j]]).T,
                  color='#237a57' if r.distance_A<=5 else '#d07c2c',alpha=.85,linewidth=1.4)
        s=next(s for s in summary if s['method']==method and s['top_k']==20)
        ax.set_title(f'{method.upper()} Top20 | contacts {s["contacts"]}/{s["evaluable"]} evaluable\nEvaluable {s["evaluable"]}/20; 9VGM chain A')
        ax.set(xlim=(center[0]-radius,center[0]+radius),ylim=(center[1]-radius,center[1]+radius),zlim=(center[2]-radius,center[2]+radius))
        ax.set_box_aspect((1,1,1));ax.view_init(elev=18,azim=40);ax.set_axis_off()
    fig.legend(handles=[Line2D([0],[0],color='#aeb8c2',label='Cα trace'),Line2D([0],[0],color='#237a57',label='Heavy-atom distance ≤5 Å'),
      Line2D([0],[0],color='#d07c2c',label='Heavy-atom distance >5 Å')],loc='lower center',ncol=3)
    fig.suptitle('High-scoring pairs on the wild-type RosC construct\nLines connect Cα atoms; contact labels use minimum heavy-atom distance')
    for ext in ['png','svg']:fig.savefig(figs/f'figure3_structure_contacts.{ext}',bbox_inches='tight')
    plt.close(fig)
    print(json.dumps({'entity':{k:v for k,v in entity_report.items() if not k.endswith('sequence')},'contacts':summary},indent=2))

if __name__=='__main__':main()
