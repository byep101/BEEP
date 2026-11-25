#!/usr/bin/env python3
"""RosC Stage 2 diagnostics; frozen Stage 1 files are read-only.

No functional family assignment and no MIp/DCA is performed. Python >=3.10,
numpy, pandas, scipy and matplotlib. Optional FastTree runs exploratory trees.
"""
from pathlib import Path
import argparse, csv, hashlib, json, math, re, shlex, subprocess, sys
from collections import Counter, defaultdict
import numpy as np
import pandas as pd

AA='ACDEFGHIKLMNPQRSTVWY'
REF='RosC_REF_BAM35932.1'
BASE=Path('rosc_project/coevolution/round1_homolog_neff_20261116')
BENCH=[107,176,248,254,277,283,286,319,354]
AA3=dict(zip('ALA CYS ASP GLU PHE GLY HIS ILE LYS LEU MET ASN PRO GLN ARG SER THR VAL TRP TYR'.split(),AA))

def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def fasta(p):
    rows=[]
    for line in Path(p).read_text(encoding='utf-8-sig').splitlines():
        if line.startswith('>'): rows.append([line[1:].split()[0],''])
        elif line.strip(): rows[-1][1]+=line.strip().upper()
    assert len(set(x[0] for x in rows))==len(rows), 'Duplicate identifiers'
    return rows
def write_fasta(p,rows):
    Path(p).write_text(''.join('>'+i+'\n'+s+'\n' for i,s in rows))
def dump(p,obj): Path(p).write_text(json.dumps(obj,ensure_ascii=False,indent=2)+'\n')
def encode(rows): return np.array([list(s) for _,s in rows])

def neighbors_and_distances(a):
    n,L=a.shape; valid=np.isin(a,list(AA)); counts=np.zeros(n,dtype=int)
    distances=np.zeros((n,n))
    for i in range(n):
        shared=(valid & valid[i]).sum(1)
        identical=((a==a[i]) & valid & valid[i]).sum(1)
        # Integer comparisons avoid floating-point threshold ambiguity.
        near=(shared*10>=7*L)&(identical*5>=4*shared)&(shared>0)
        near[i]=True  # self is included by the frozen Stage 1 definition
        counts[i]=near.sum()
        distances[i]=1-np.divide(identical,shared,out=np.zeros(n),where=shared>0)
    assert np.all(counts>=1)
    return counts,1/counts,distances

def ca_records(p):
    records={}
    if p.suffix=='.pdb':
        for line in p.read_text().splitlines():
            if not line.startswith('ATOM  ') or line[12:16].strip()!='CA': continue
            if line[16] not in ' A': continue
            key=(line[21],int(line[22:26]),line[26].strip())
            if key not in records or float(line[54:60])>records[key]['occupancy']:
                records[key]={'aa':AA3.get(line[17:20],'X'),'occupancy':float(line[54:60]),'B':float(line[60:66])}
    else:
        lines=p.read_text().splitlines(); cols=[]; in_atoms=False
        for line in lines:
            if line.startswith('_atom_site.'):
                cols.append(line.strip()); in_atoms=True; continue
            if not in_atoms: continue
            if line.startswith('#'):
                if cols: break
                continue
            if not line.strip() or line=='loop_': continue
            vals=shlex.split(line)
            if len(vals)!=len(cols): raise ValueError('Unexpected atom_site row')
            r=dict(zip(cols,vals))
            if r['_atom_site.group_PDB']!='ATOM' or r['_atom_site.label_atom_id']!='CA': continue
            if r.get('_atom_site.pdbx_PDB_model_num','1')!='1': continue
            if r.get('_atom_site.label_alt_id','.') not in ['.','?','A']: continue
            ins=r.get('_atom_site.pdbx_PDB_ins_code','?'); ins='' if ins in '.?' else ins
            key=(r['_atom_site.auth_asym_id'],int(r['_atom_site.auth_seq_id']),ins)
            rec={'aa':AA3.get(r['_atom_site.auth_comp_id'],'X'),'occupancy':float(r['_atom_site.occupancy']),'B':float(r['_atom_site.B_iso_or_equiv'])}
            if key not in records or rec['occupancy']>records[key]['occupancy']: records[key]=rec
    return records

def parse_newick(s):
    tokens=re.findall(r'[(),:;]|[^(),:;\s]+',s); k=0
    def node():
        nonlocal k
        children=[]; name=''; support=None; length=0.
        if tokens[k]=='(':
            k+=1; children.append(node())
            while tokens[k]==',': k+=1; children.append(node())
            assert tokens[k]==')'; k+=1
            if tokens[k] not in [':',',',')',';']:
                support=float(tokens[k]); k+=1
        else: name=tokens[k]; k+=1
        if tokens[k]==':': k+=1; length=float(tokens[k]); k+=1
        return {'name':name,'children':children,'support':support,'length':length}
    return node()
def tree_leaves(n):
    if not n['children']: return {n['name']}
    return set().union(*(tree_leaves(c) for c in n['children']))
def splits(n):
    total=tree_leaves(n); out={}
    def walk(x):
        subset=tree_leaves(x); other=total-subset
        if min(len(subset),len(other))>=2:
            a=tuple(sorted(subset)); b=tuple(sorted(other)); key=min((a,b),key=lambda v:(len(v),v))
            out[key]=x['support']
        for c in x['children']: walk(c)
    walk(n); return out

def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--source-root',type=Path,required=True)
    ap.add_argument('--out',type=Path,required=True); ap.add_argument('--fasttree',type=Path)
    args=ap.parse_args(); src=args.source_root.resolve(); out=args.out.resolve()
    if out.exists(): raise SystemExit('Output exists; choose a new path')
    out.mkdir(parents=True); b=src/BASE
    for d in ['tables','figures','trees']: (out/d).mkdir()
    manifest=json.loads((b/'run_manifest.json').read_text())
    checks=[]
    for rel,expected in manifest['authoritative_outputs'].items():
        actual=sha(b/rel); checks.append({'file':rel,'expected':expected,'actual':actual,'match':actual==expected})
    assert all(c['match'] for c in checks), 'Frozen input hash mismatch'
    pd.DataFrame(checks).to_csv(out/'tables/input_hash_check.tsv',sep='\t',index=False)
    full=fasta(b/'03_msa/RosC_full_MSA.faa'); model=fasta(b/'04_prepare/focus_cov70.faa')
    ref=fasta(b/'00_reference/RosC_reference.faa')[0][1]
    ids=[i for i,_ in model]; full_d=dict(full); assert REF in ids
    assert len({len(s) for _,s in full})==1 and len({len(s) for _,s in model})==1
    ref_cols=[i for i,c in enumerate(full_d[REF]) if c!='-']
    assert ''.join(full_d[REF][i] for i in ref_cols)==ref
    projected=[(i,''.join(full_d[i][j] for j in ref_cols)) for i in ids]
    amap=pd.read_csv(b/'04_prepare/column_map.tsv',sep='\t',encoding='utf-8-sig')
    mask=(amap.status=='retained').to_numpy()
    assert len(ref_cols)==len(amap)==405
    assert all(''.join(np.array(list(s))[mask])==dict(model)[i] for i,s in projected)
    ma=encode(model); pa=encode(projected); N,L=ma.shape
    counts,weights,dist=neighbors_and_distances(ma)
    archived=np.loadtxt(b/'04_prepare/weights.txt'); max_delta=float(np.max(abs(weights-archived)))
    assert max_delta<1e-12
    assert len(set(s for _,s in model))==N
    occ=np.isin(pa,list(AA)).mean(0); wocc=np.isin(pa,list(AA)).T@weights/weights.sum()
    assert np.allclose(occ,amap.final_occupancy,atol=1e-6)
    site=[]
    for j in range(405):
        valid=np.isin(pa[:,j],list(AA)); cnt=Counter(pa[valid,j]); entropy=0.
        if valid.any():
            probs=np.array(list(cnt.values()))/valid.sum(); entropy=float(-(probs*np.log2(probs)).sum())
        site.append({'reference_position':j+1,'reference_aa':ref[j],
          'full_msa_column':ref_cols[j]+1,'model_column':int(amap.iloc[j].model_column) if mask[j] else '',
          'observed_count':int(valid.sum()),'gap_or_ambiguous_count':int((~valid).sum()),
          'occupancy_unweighted':float(occ[j]),'occupancy_weighted_frozen_model':float(wocc[j]),
          'nongap_entropy_bits_unweighted':entropy,'status':amap.iloc[j].status,
          'residue_counts':json.dumps(dict(sorted(cnt.items()))),
          'reference_aa_count':int((pa[:,j]==ref[j]).sum())})
    sites=pd.DataFrame(site); sites.to_csv(out/'tables/site_diagnostics.tsv',sep='\t',index=False)
    sites[sites.reference_position.between(160,195)].to_csv(out/'tables/FG_loop_160_195.tsv',sep='\t',index=False)
    prov=pd.read_csv(b/'05_qc/candidate_provenance.tsv',sep='\t').set_index('sequence_id')
    screen=pd.read_csv(b/'02_intake/screen/screen_audit.tsv',sep='\t',encoding='utf-8-sig').set_index('candidate_id')
    candidate=[]; ref_index=ids.index(REF)
    for i,rid in enumerate(ids):
        isref=rid==REF
        p={} if isref else prov.loc[rid].to_dict(); s={} if isref else screen.loc[rid].to_dict()
        candidate.append({'sequence_id':rid,'accession':'BAM35932.1' if isref else p['accession'],
          'organism':'Micromonospora rosaria IFO 13697' if isref else p['organism'],
          'role':'reference' if isref else 'provisional_candidate','weight':weights[i],
          'neighbor_count':counts[i],'reference_identity_on_shared_focus':1-dist[ref_index,i],
          'RosC_blast_identity':100 if isref else s['RosC_pident'],
          'RosC_RosD_bitscore_ratio':None if isref else s['RosC_bitscore']/s['RosD_bitscore'],
          'L176_aligned_residue':pa[i,175],'loop_160_195_occupancy':np.isin(pa[i,159:195],list(AA)).mean(),
          'bgc_status':'reference_locus_available' if isref else 'not_reviewed',
          'orthology_status':'reference' if isref else 'not_established'})
    cand=pd.DataFrame(candidate); cand.to_csv(out/'tables/candidate_diagnostics.tsv',sep='\t',index=False)
    # Review queue samples diversity and missingness; it does not filter the model.
    selected=[ref_index]; reasons={ref_index:'RosC reference'}
    near=np.argsort(dist[ref_index],kind='stable')
    for i in [x for x in near if x!=ref_index][:4]: selected.append(int(i)); reasons[int(i)]='Four nearest candidates on shared focus sites'
    for state in [True,False]:
        eligible=[i for i in range(N) if (pa[i,175]=='-')==state and i not in selected]
        if eligible:
            i=min(eligible,key=lambda x:(dist[ref_index,x],ids[x])); selected.append(i); reasons[i]='Nearest unselected L176 '+('gap' if state else 'observed')+' example'
    while len(selected)<17:
        eligible=[i for i in range(N) if i not in selected]
        i=max(eligible,key=lambda x:(float(dist[x,selected].min()),-x)); selected.append(i); reasons[i]='Diversity sampling by maximin shared-site distance'
    queue=cand.iloc[selected].copy(); queue.insert(0,'review_order',range(1,len(queue)+1)); queue['selection_reason']=[reasons[i] for i in selected]
    for name in ['assembly_accession','nucleotide_accession','CDS_start','CDS_end','strand','protein_match','neighboring_PKS_evidence','RosD_like_neighbor_evidence','source_URL','reviewer','review_date','review_decision']:
        queue[name]=''
    queue.to_csv(out/'tables/BGC_review_queue.tsv',sep='\t',index=False)
    all_review=cand[cand.role=='provisional_candidate'].copy()
    for name in ['assembly_accession','nucleotide_accession','CDS_start','CDS_end','strand','protein_match','neighboring_PKS_evidence','RosD_like_neighbor_evidence','source_URL','reviewer','review_date','review_decision']:
        all_review[name]=''
    all_review.to_csv(out/'tables/BGC_review_all_candidates.tsv',sep='\t',index=False)
    # Full coordinate coverage check before reporting selected structural sites.
    structural=[]; chainq=[]
    pdbdir=src/'rosc_project/data/raw/pdb'
    for pdbid,filename in [('9VGM','9VGM_RosC.pdb'),('9VGN','9VGN_RosC.pdb'),('9VGQ','9VGQ.cif'),('9VGP','9VGP_RosC.pdb'),('9VGO','9VGO.cif')]:
        records=ca_records(pdbdir/filename)
        for chain in sorted({k[0] for k in records}):
            # Deposited DBREF/struct_ref_seq maps native RosC 22..405.
            # Author positions 18..21 are expression-tag residues, not native sites.
            observed={pos:r for (ch,pos,ins),r in records.items() if ch==chain and not ins and 22<=pos<=405}
            mismatches=[f'{ref[pos-1]}{pos}{r["aa"]}' for pos,r in observed.items() if r['aa']!=ref[pos-1]]
            expected={'P107S','L176Q'} if pdbid=='9VGN' else set()
            unexpected=set(mismatches)-expected
            assert not unexpected,(pdbid,chain,unexpected)
            chainq.append({'PDB':pdbid,'author_chain':chain,'native_mapping_start':22,'native_mapping_end':405,'observed_CA_reference_positions':len(observed),'expression_tag_CA_excluded':sum(ch==chain and pos<22 for ch,pos,ins in records),'observed_mismatches':';'.join(mismatches),'unexpected_mismatch_count':len(unexpected),'source_sha256':sha(pdbdir/filename)})
            for pos in BENCH:
                r=observed.get(pos); structural.append({'PDB':pdbid,'author_chain':chain,'reference_position':pos,'reference_aa':ref[pos-1],
                  'observed_aa':r['aa'] if r else '', 'status':'observed' if r else 'no_CA_coordinate',
                  'CA_B_factor':r['B'] if r else '', 'model_column':site[pos-1]['model_column']})
    pd.DataFrame(chainq).to_csv(out/'tables/structure_chain_QC.tsv',sep='\t',index=False)
    pd.DataFrame(structural).to_csv(out/'tables/structure_benchmark_map.tsv',sep='\t',index=False)
    # Reference locus is context, not evidence for every candidate.
    gb=(src/'rosc_project/data/raw/ncbi/AB740326.1_RosC_RosD_Micromonospora_rosaria_IFO13697.gb').read_text()
    genes=[]
    for match in re.finditer(r'^     CDS\s+([^\n]+)\n(.*?)(?=^     \S|^ORIGIN)',gb,re.M|re.S):
        location,body=match.groups(); nums=[int(v) for v in re.findall(r'\d+',location)]
        def qualifier(key):
            q=re.search('/'+key+r'="([^"]+)"',body); return re.sub(r'\s+',' ',q.group(1)).strip() if q else ''
        genes.append({'locus':'AB740326.1','start_1based':min(nums),'end_1based':max(nums),'strand':'-' if 'complement' in location else '+','partial':('>' in location or '<' in location),'gene':qualifier('gene'),'protein_id':qualifier('protein_id'),'product':qualifier('product')})
    pd.DataFrame(genes).to_csv(out/'tables/reference_locus_features.tsv',sep='\t',index=False)
    tree_summary={'status':'NOT_RUN'}; tree_commands=[]
    if args.fasttree:
        binary=args.fasttree.resolve(); trees=[]
        positions=amap.loc[mask,'reference_position'].to_numpy()
        coremask=(positions<160)|(positions>195)
        for label,colmask in [('primary',np.ones(L,dtype=bool)),('without_160_195',coremask)]:
            rows=[(rid,''.join(ma[i,colmask])) for i,rid in enumerate(ids)]
            fp=out/'trees'/f'{label}.faa'; write_fasta(fp,rows)
            cmd=[str(binary),'-lg','-gamma','-seed','20261118','-log',str(out/'trees'/f'{label}.log'),str(fp)]
            tree_commands.append(cmd)
            with (out/'trees'/f'{label}.nwk').open('w') as stdout,(out/'trees'/f'{label}.stderr.log').open('w') as stderr:
                subprocess.run(cmd,stdout=stdout,stderr=stderr,check=True)
            tree=parse_newick((out/'trees'/f'{label}.nwk').read_text()); assert tree_leaves(tree)==set(ids)
            trees.append(tree)
        sa,sb=map(splits,trees); common=set(sa)&set(sb); diff=set(sa)^set(sb)
        tree_summary={'status':'COMPLETE_EXPLORATORY','software':'FastTree 2.2.0','model':'LG+CAT20 search; Gamma20 branch length rescaling','seed':20261118,
          'primary_sites':L,'without_160_195_sites':int(coremask.sum()),'leaves':N,'primary_nontrivial_splits':len(sa),'core_nontrivial_splits':len(sb),'shared_splits':len(common),
          'RF_distance':len(diff),'normalized_RF':len(diff)/(len(sa)+len(sb)),
          'support_type':'SH-like local support; not bootstrap','RosD_included':False,'orthology_certified':False,
          'binary_sha256':sha(binary),'commands_note':'Exact argv captured in run_manifest; logs retained'}
    summary={'run_id':'round2_scope_loop_review_20261118','source_commit':'467e9b9fa398e6b82450bdfa5b5e10615c280fb0','source_stage1':str(BASE),
      'N':N,'L':L,'full_MSA_columns':len(full[0][1]),'reference_length':len(ref),'Neff_recomputed':float(weights.sum()),'Neff_per_L':float(weights.sum()/L),'max_weight_delta':max_delta,
      'hash_checks_pass':len(checks),'L176_observed':int((pa[:,175]!='-').sum()),'L176_gap':int((pa[:,175]=='-').sum()),'L176_unweighted_occupancy':float(occ[175]),'L176_weighted_occupancy':float(wocc[175]),
      'P107_counts':dict(Counter(pa[:,106])),'L176_counts':dict(Counter(pa[:,175])),
      'review_queue_candidates':len(queue)-1,'structure_chains_checked':len(chainq),'reference_locus_CDS_count':len(genes),
      'tree':tree_summary,'MIp_DCA_status':'NOT_RUN','family_scope':'provisional RosC-preferred P450 set','biological_gate':'HOLD',
      'remaining':['Independent alignment method comparison','RosD and curated functional comparators in phylogeny','Candidate genome neighborhood review','BGC source split reconciliation'],
      'scope_note':'No thresholds or frozen Stage 1 outputs were changed; review queue is not a curated ortholog set.'}
    dump(out/'summary.json',summary)
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
    fig,ax=plt.subplots(figsize=(8,3.5)); x=np.arange(160,196)
    ax.plot(x,occ[159:195]*100,'o-',label='Unweighted occupancy',color='#176B87',markersize=3)
    ax.plot(x,wocc[159:195]*100,'--',label='Weighted occupancy (frozen weights)',color='#C46A27')
    ax.axhline(70,color='#777',linestyle=':',label='Frozen 70% cutoff'); ax.axvline(176,color='#B03A48',alpha=.5)
    ax.set(xlabel='BAM35932.1 reference position',ylabel='Observed standard amino acids (%)',ylim=(0,105),title='RosC FG-loop alignment diagnostics')
    ax.legend(fontsize=8,loc='lower right'); fig.tight_layout(); fig.savefig(out/'figures/FG_loop_occupancy.png',dpi=180); plt.close(fig)
    # Distance ordering only; this heatmap is not a phylogenetic tree.
    order=np.argsort(dist[ref_index],kind='stable'); observed=np.isin(pa[order,159:195],list(AA)).astype(int)
    fig,ax=plt.subplots(figsize=(8,3.7)); ax.imshow(observed,aspect='auto',interpolation='nearest',cmap='Blues',extent=(159.5,195.5,N,0),vmin=0,vmax=1)
    ax.set(xlabel='BAM35932.1 reference position',ylabel='Sequences ordered by distance to RosC',title='FG-loop observed positions (blue) and gaps (white)')
    ax.axvline(176,color='#C46A27',lw=.7); fig.tight_layout(); fig.savefig(out/'figures/FG_loop_gaps.png',dpi=180);plt.close(fig)
    dump(out/'run_manifest.json',{'python':sys.version,'source_commit':summary['source_commit'],'argv':sys.argv,'analysis_script_sha256':sha(__file__),
      'inputs':{str(p.relative_to(src)):sha(p) for p in src.rglob('*') if p.is_file()},'tree_commands':tree_commands,'output_status':'diagnostics_complete_biology_HOLD','MIp_DCA_run':False})
    with (out/'SHA256SUMS.tsv').open('w') as f:
        f.write('file\tsha256\n')
        for p in sorted(out.rglob('*')):
            if p.is_file() and p.name!='SHA256SUMS.tsv': f.write(str(p.relative_to(out))+'\t'+sha(p)+'\n')
    print(json.dumps(summary,ensure_ascii=False,indent=2))

if __name__=='__main__': main()
