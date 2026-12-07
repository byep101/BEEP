"""Frozen TamI structural validation, exact-separation nulls, and residue review."""
import csv
import hashlib
import importlib.metadata
import json
import math
import sys
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from scipy.spatial.distance import cdist
from scipy.stats import spearmanr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

RUN = Path(__file__).resolve().parents[1]
PROJECT = RUN.parents[1]
FROZEN = PROJECT / 'coevolution/round2/TamI_round2_supplemental_search_v1'
OUT = RUN / 'results/structure'
FIG = RUN / 'results/figures'
AA = dict(zip('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split(), 'ARNDCQEGHILKMFPSTWYV'))
SEED = 20261207
REPLICATES = 10000


def rows(p, sep=','):
    with p.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f, delimiter=sep))


def write(p, records):
    assert records, p
    fields = list(dict.fromkeys(k for r in records for k in r))
    with p.open('w', encoding='utf-8-sig', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fields, lineterminator='\n')
        w.writeheader(); w.writerows(records)


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def structure(code, ref, cmap):
    """Use deposited polymer scheme, including unresolved residues, for mapping."""
    cifpath = PROJECT / f'data/raw/pdb/{code}.cif'
    cif = MMCIF2Dict(str(cifpath))
    scheme = {}
    for k, chain in enumerate(cif['_pdbx_poly_seq_scheme.pdb_strand_id']):
        if chain != 'A':
            continue
        def s(name): return cif['_pdbx_poly_seq_scheme.' + name][k]
        p = int(s('pdb_seq_num'))
        if 2 <= p <= len(ref):
            assert AA[s('mon_id')] == ref[p-1], (code, p, s('mon_id'), ref[p-1])
            assert s('pdb_ins_code') in ['.', '?']
            scheme[int(s('seq_id'))] = dict(ref=p, label_chain=s('asym_id'), entity=s('entity_id'), aa=AA[s('mon_id')])
    assert len(scheme) == (412 if code == '6XA2' else 411)
    assert sorted(x['ref'] for x in scheme.values()) == list(range(2, 414 if code == '6XA2' else 413))
    groups, ligand, iron = {}, {}, {}
    for k, chain in enumerate(cif['_atom_site.auth_asym_id']):
        if chain != 'A' or cif['_atom_site.pdbx_PDB_model_num'][k] != '1': continue
        def a(name): return cif['_atom_site.'+name][k]
        if a('type_symbol').upper() in ['H', 'D'] or float(a('occupancy')) <= 0: continue
        name, comp, alt, occ = a('auth_atom_id'), a('label_comp_id'), a('label_alt_id'), float(a('occupancy'))
        xyz = np.array([float(a('Cartn_'+axis)) for axis in 'xyz'])
        n = int(a('label_seq_id')) if a('label_seq_id') not in ['.', '?'] else None
        if a('group_PDB') == 'ATOM' and n in scheme:
            meta = scheme[n]; p = meta['ref']
            assert a('label_asym_id') == meta['label_chain'] and a('label_entity_id') == meta['entity']
            assert int(a('auth_seq_id')) == p and AA[comp] == meta['aa']
            assert a('pdbx_PDB_ins_code') in ['.', '?']
            target = groups.setdefault(p, {})
        elif comp == 'V0A': target = ligand
        elif comp == 'HEM' and name == 'FE': target = iron
        else: continue
        if name not in target or (-occ, alt) < (-target[name][0], target[name][1]):
            target[name] = (occ, alt, xyz)
    coords = {p: np.array([v[2] for v in g.values()]) for p, g in groups.items()}
    names = {p: list(g) for p, g in groups.items()}
    ca = {p: g['CA'][2] for p, g in groups.items() if 'CA' in g}
    ligandxyz = np.array([x[2] for x in ligand.values()]) if ligand else None
    ironxyz = np.array([x[2] for x in iron.values()]) if iron else None
    mapping = []
    byref = {s['ref']: (n, s) for n, s in scheme.items()}
    for p, aa in enumerate(ref, 1):
        n, s = byref.get(p, (None, {}))
        mapping.append(dict(reference=p, aa=aa, model_column=cmap[p]['model_column'],
            entity=s.get('entity', ''), label_chain=s.get('label_chain', ''), entity_position=n,
            author_chain='A' if n else '', author_number=p if n else '',
            mapping_status='exact_polymer_scheme' if n else 'reference_outside_native_construct',
            coordinate_available=int(p in coords), CA_available=int(p in ca), atom_count=len(groups.get(p, {}))))
    write(OUT / f'{code}_A_residue_mapping.csv', mapping)
    qc = dict(pdb=code, native_mapped=len(scheme), observed_native=len(coords),
              unresolved_native=sorted(set(byref)-set(coords)),
              outside_native_construct=sorted(set(range(1,414))-set(byref)),
              substrate_atoms=len(ligand), heme_Fe_atoms=len(iron), cif_sha256=digest(cifpath),
              native_sequence_mismatches=0,
              mapping='CIF polymer scheme -> reference 2..413 (6XA2), 2..412 (6XA3); exact amino-acid checks; author chain A fixed in advance',
              atom_policy='model 1; occupancy>0; non-H/D; highest occupancy per atom, lexical altloc ties')
    return dict(coords=coords, names=names, ca=ca, ligand=ligandxyz, iron=ironxyz, qc=qc)


def min_dist(s, i, j):
    if i not in s['coords'] or j not in s['coords']: return math.nan, '', ''
    ds = cdist(s['coords'][i], s['coords'][j]); idx = np.unravel_index(np.argmin(ds), ds.shape)
    return float(ds[idx]), s['names'][i][idx[0]], s['names'][j][idx[1]]


def null_summary(distances, separation, chosen, rng):
    """Exact |i-j| matching; independent without-replacement samples per stratum.

    Hypergeometric draws give the exact contact-count distribution for this
    finite-universe sampling scheme without materializing random pair lists.
    """
    evaluable = chosen[np.isfinite(distances[chosen])]
    hits = int(np.sum(distances[evaluable] <= 5))
    counts = Counter(separation[evaluable])
    simulated = np.zeros(REPLICATES, dtype=int)
    strata = []
    for sep, draw in sorted(counts.items()):
        pool = distances[(separation == sep) & np.isfinite(distances)]
        good = int(np.sum(pool <= 5)); bad = len(pool)-good
        simulated += rng.hypergeometric(good, bad, draw, size=REPLICATES)
        strata.append(dict(separation=int(sep), pool_pairs=len(pool), pool_contacts=good, selected_pairs=draw))
    n = len(evaluable)
    return dict(total=len(chosen), evaluable=n, contacts=hits, fraction=hits/n if n else None,
                null_mean_contacts=float(simulated.mean()), null_mean_fraction=float(simulated.mean()/n) if n else None,
                null_q025=float(np.quantile(simulated, .025)), null_q975=float(np.quantile(simulated, .975)),
                enrichment_over_matched_null=float(hits/simulated.mean()) if simulated.mean() else None,
                empirical_p_ge=(1+int(np.sum(simulated >= hits)))/(REPLICATES+1)), strata


def main():
    OUT.mkdir(parents=True, exist_ok=True); FIG.mkdir(parents=True, exist_ok=True)
    sys.path.insert(0, str(RUN/'reference_package'))
    import check_tami
    common, sites, oldatoms, _ = check_tami.analyse(PROJECT.parent, RUN/'results/manual_recheck')
    ref = ''.join(x.strip() for x in (PROJECT/'data/raw/ncbi/ADC79647.1_TamI_Streptomyces_307-9.fasta').read_text().splitlines() if not x.startswith('>'))
    assert len(ref) == 413
    cmap = {int(r['reference_position']):r for r in rows(FROZEN/'06_final_msa/prepare/column_map.tsv', '\t')}
    structures = {code: structure(code, ref, cmap) for code in ['6XA2', '6XA3']}
    # Independent PDB/CIF consistency for all primary-chain native atoms.
    for p, arr in structures['6XA2']['coords'].items():
        assert set(structures['6XA2']['names'][p]) == set(oldatoms[p])
        for name, xyz in zip(structures['6XA2']['names'][p], arr):
            assert np.array_equal(xyz, oldatoms[p][name].xyz)
    scores = FROZEN/'07_coevolution'
    mi = rows(scores/'MIp_pairs.csv')
    eligible = [r for r in mi if r['eligible_nonlocal_variable'] == '1']
    assert len(eligible) == 75137
    keys = [(int(r['reference_i']),int(r['reference_j'])) for r in eligible]
    lookup = {key:k for k,key in enumerate(keys)}
    assert len(lookup) == len(keys)
    mip = np.array([float(r['mip']) for r in eligible])
    dca_dict = {(int(r['reference_i']), int(r['reference_j'])):float(r['cn']) for r in rows(scores/'dca/DCA_pairs.csv')}
    dca = np.array([dca_dict[key] for key in keys])
    positions = np.array(keys); separation = positions[:,1]-positions[:,0]
    assert separation.min() == 6
    orders = {method: np.array(sorted(range(len(keys)),key=lambda k:(-values[k],*keys[k])))
              for method,values in [('MIp',mip), ('DCA',dca)]}
    ranks = {}
    for method, order in orders.items():
        rank = np.empty(len(order),dtype=int); rank[order] = np.arange(1,len(order)+1); ranks[method]=rank
    intersection = [k for k in orders['MIp'][:50] if ranks['DCA'][k]<=50]
    assert [keys[k] for k in intersection] == [(r['i'],r['j']) for r in common]
    dists, pairatoms, ligdist, fedist = {}, {}, {}, {}
    qc = []
    for code, s in structures.items():
        vals = [min_dist(s,*pair) for pair in keys]
        dists[code] = np.array([x[0] for x in vals]); pairatoms[code]=vals
        for name, target in [('substrate',s['ligand']), ('heme_Fe',s['iron'])]:
            dest = {p:float(cdist(arr,target).min()) for p,arr in s['coords'].items()} if target is not None else {}
            (ligdist if name=='substrate' else fedist)[code]=dest
        qc.append(s['qc'])
        print(code, 'evaluable pairs', int(np.isfinite(dists[code]).sum()), flush=True)
    (OUT/'structure_QC.json').write_text(json.dumps(qc,indent=2)+'\n')
    allpairs=[]
    for k,(i,j) in enumerate(keys):
        row=dict(reference_i=i,reference_j=j,pair=f'{ref[i-1]}{i}-{ref[j-1]}{j}',
                 model_i=eligible[k]['model_i'],model_j=eligible[k]['model_j'],separation=j-i,
                 MIp=float(mip[k]),DCA_CN=float(dca[k]),MIp_rank=int(ranks['MIp'][k]),DCA_rank=int(ranks['DCA'][k]))
        for code in structures:
            distance,ai,aj=pairatoms[code][k]
            row.update({code+'_min_heavy_A':distance if math.isfinite(distance) else 'NA',
                        code+'_atom_i':ai,code+'_atom_j':aj,
                        code+'_contact5A':int(distance<=5) if math.isfinite(distance) else 'NA'})
        row['closest_endpoint_to_substrate_A']=min(ligdist['6XA2'][p] for p in [i,j]) if all(p in ligdist['6XA2'] for p in [i,j]) else 'NA'
        allpairs.append(row)
    write(OUT/'all_eligible_pairs_structural.csv', allpairs)
    for method, order in orders.items():
        write(OUT/f'{method}_top100_structural.csv', [dict(rank=n,**allpairs[k]) for n,k in enumerate(order[:100],1)])
    write(OUT/'consensus_top50_both_structures.csv',[allpairs[k] for k in intersection])
    selections = {f'{m}_top{k}':order[:k] for m,order in orders.items() for k in [20,50,100,200,401]}
    selections['shared_top50'] = np.array(intersection)
    rng=np.random.default_rng(SEED)
    summaries=[]; strata_all=[]; threshold=[]
    for code, distances in dists.items():
        for label, chosen in selections.items():
            summary, strata = null_summary(distances,separation,chosen,rng)
            summaries.append(dict(structure=code,selection=label,**summary))
            strata_all.extend(dict(structure=code,selection=label,**r) for r in strata)
            for cutoff in [4.,5.,8.]:
                valid=distances[chosen]; valid=valid[np.isfinite(valid)]
                threshold.append(dict(structure=code,selection=label,cutoff_A=cutoff,contacts=int(np.sum(valid<=cutoff)),
                                      evaluable=len(valid),total=len(chosen),fraction=float(np.mean(valid<=cutoff))))
    write(OUT/'contact_summary_matched_null.csv',summaries)
    write(OUT/'null_strata.csv',strata_all)
    write(OUT/'contact_threshold_sensitivity.csv',threshold)
    paired=[]
    for label,chosen in selections.items():
        keep=chosen[np.isfinite(dists['6XA2'][chosen]) & np.isfinite(dists['6XA3'][chosen])]
        hit2=dists['6XA2'][keep]<=5;hit3=dists['6XA3'][keep]<=5
        paired.append(dict(selection=label,total=len(chosen),evaluable_in_both=len(keep),
            contacts_6XA2=int(hit2.sum()),contacts_6XA3=int(hit3.sum()),
            fraction_6XA2=float(hit2.mean()),fraction_6XA3=float(hit3.mean()),
            contact_in_both=int((hit2&hit3).sum()),contact_in_6XA2_only=int((hit2&~hit3).sum()),
            contact_in_6XA3_only=int((~hit2&hit3).sum()),noncontact_in_both=int((~hit2&~hit3).sum())))
    write(OUT/'paired_evaluable_contact_summary.csv',paired)
    baseline=[]
    for code,distances in dists.items():
        for lo,hi,label in [(6,11,'6-11'),(12,23,'12-23'),(24,49,'24-49'),(50,999,'50+'),(6,999,'all')]:
            valid=distances[(separation>=lo)&(separation<=hi)&np.isfinite(distances)]
            baseline.append(dict(structure=code,separation_bin=label,evaluable=len(valid),contacts=int(np.sum(valid<=5)),fraction=float(np.mean(valid<=5))))
    write(OUT/'eligible_pool_contact_baseline.csv',baseline)
    # Full residue table keeps alignment exclusion and invariance explicit.
    ent={int(r['reference_position']):r for r in rows(scores/'site_entropy.tsv','\t')}
    maxima={}; site_ranks={}
    for method,values in [('MIp',mip),('DCA',dca)]:
        best={}
        for k,pair in enumerate(keys):
            for p in pair:
                if p not in best or values[k]>values[best[p]]:best[p]=k
        maxima[method]=best
        site_ranks[method]={p:1+sum(values[j]>values[k] for j in best.values()) for p,k in best.items()}
    annotations=[]
    for p,aa in enumerate(ref,1):
        row=dict(reference=p,aa=aa,model_column=cmap[p]['model_column'],alignment_status=cmap[p]['status'],
                 entropy_nats=ent.get(p,{}).get('entropy_nats','NA'),variable=ent.get(p,{}).get('variable','NA'),
                 known_Leu_benchmark=int(p in [101,244,295]),substrate_pocket5A=int(ligdist['6XA2'][p]<=5) if p in ligdist['6XA2'] else 'NA')
        for method in orders:
            k=maxima[method].get(p)
            row[method+'_residue_rank']=site_ranks[method].get(p,'NA')
            row[method+'_best_partner']=next(q for q in keys[k] if q!=p) if k is not None else 'NA'
            row[method+'_best_pair_rank']=int(ranks[method][k]) if k is not None else 'NA'
        for code in structures:
            row[code+'_observed']=int(p in structures[code]['coords'])
            row[code+'_substrate_A']=ligdist[code].get(p,'NA')
            row[code+'_heme_Fe_A']=fedist[code].get(p,'NA')
        annotations.append(row)
    write(OUT/'residue_annotation.csv',annotations)
    write(OUT/'pocket_residue_review.csv',[r for r in annotations if r['substrate_pocket5A']==1 or r['known_Leu_benchmark']])
    for old in sites:
        r=annotations[old['reference']-1]
        assert r['MIp_residue_rank']==int(old['MIp_rank']) and r['DCA_residue_rank']==int(old['DCA_CN_rank'])
        assert abs(r['6XA2_substrate_A']-old['to_substrate_A'])<1e-6
    # P20/P170: all eight deposited chains, intra-chain only. No symmetry-mate search.
    chain_groups={}
    for line in (PROJECT/'data/raw/pdb/6XA2_TamI_tirandamycinC_bound.pdb').read_text().splitlines():
        if line[:6].strip()!='ATOM' or line[26]!=' ' or line[76:78].strip() in ['H','D']:continue
        p=int(line[22:26]);occ=float(line[54:60])
        if p not in [20,170] or occ<=0:continue
        assert line[17:20]=='PRO'
        group=chain_groups.setdefault(line[21],{}).setdefault(p,{})
        name=line[12:16].strip();alt=line[16];xyz=np.array([float(line[k:k+8]) for k in [30,38,46]])
        if name not in group or (-occ,alt)<(-group[name][0],group[name][1]):group[name]=(occ,alt,xyz)
    review=[]
    for chain,groups in sorted(chain_groups.items()):
        if 20 in groups and 170 in groups:
            distance=float(cdist([v[2] for v in groups[20].values()],[v[2] for v in groups[170].values()]).min())
            review.append(dict(structure='6XA2',chain=chain,pair='P20-P170',distance_A=distance,contact5A=int(distance<=5)))
    k=lookup[(20,170)]
    review.append(dict(structure='6XA3',chain='A',pair='P20-P170',distance_A=float(dists['6XA3'][k]),contact5A=int(dists['6XA3'][k]<=5)))
    write(OUT/'P20_P170_chain_review.csv',review)
    rho=float(spearmanr(mip,dca).statistic)
    summary=dict(date='2026-12-07',eligible_pairs=len(keys),reference_length=413,model_length=401,N=457,
        frozen_Neff=190.19749270403068,shared_top50=len(intersection),Spearman_MIp_DCA=rho,
        null=dict(seed=SEED,replicates=REPLICATES,matching='exact reference sequence separation',
                  sampling='without replacement within each separation stratum; evaluable eligible pair pool',
                  inference='structural enrichment conditional on this pool; not a phylogeny-aware MSA null or functional accuracy'),
        structures=qc,software={p:importlib.metadata.version(p) for p in ['numpy','scipy','biopython','matplotlib']})
    (OUT/'analysis_summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none'})
    fig,axes=plt.subplots(1,2,figsize=(11.5,4.5),layout='constrained')
    for ax,code in zip(axes,structures):
        for method,color in [('MIp','#16798d'),('DCA','#9c3982')]:
            order=orders[method][:401]; valid=np.isfinite(dists[code][order]); hits=(dists[code][order]<=5)&valid
            curve=np.divide(np.cumsum(hits),np.cumsum(valid),out=np.full(len(order),np.nan),where=np.cumsum(valid)>0)
            ax.plot(np.arange(1,402),curve,label=method,color=color,lw=2)
            selected=[r for r in summaries if r['structure']==code and r['selection'].startswith(method+'_')]
            ax.scatter([int(r['selection'].split('top')[-1]) for r in selected],[r['null_mean_fraction'] for r in selected],marker='x',color=color,s=42)
        ax.set(title=code+' chain A',xlabel='Top K eligible pairs',ylabel='Contact fraction among evaluable pairs',ylim=(0,1.03),xlim=(1,401))
        ax.legend(loc='upper right')
    fig.suptitle('TamI frozen scores: minimum heavy-atom distance ≤5 Å\nCrosses: random expectation matched on exact sequence separation')
    for ext in ['png','svg']:fig.savefig(FIG/f'contact_precision_curves.{ext}',dpi=180)
    plt.close(fig)
    fig,ax=plt.subplots(figsize=(10.5,5),layout='constrained')
    labels=[allpairs[k]['pair'] for k in intersection];x=np.arange(len(labels));width=.36
    for offset,(code,color) in zip([-.18,.18],[('6XA2','#16798d'),('6XA3','#e48425')]):
        ax.bar(x+offset,[dists[code][k] for k in intersection],width,label=code+' chain A',color=color)
    ax.axhline(5,ls='--',color='#555555',label='5 Å threshold')
    ax.set_xticks(x,labels,rotation=35,ha='right');ax.set(ylabel='Minimum heavy-atom distance (Å)',title='Ten shared Top50 pairs across two TamI conformations')
    ax.legend()
    for ext in ['png','svg']:fig.savefig(FIG/f'consensus_conformation_comparison.{ext}',dpi=180)
    plt.close(fig)
    print(json.dumps(summary,ensure_ascii=False),flush=True)


if __name__=='__main__':main()
