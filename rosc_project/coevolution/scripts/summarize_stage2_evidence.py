"""Recompute alignment sensitivity and summarize independently sourced contexts."""
from pathlib import Path
import argparse,collections,csv,hashlib,importlib.util,json,os,sys
import numpy as np
from Bio import SeqIO

ROOT=Path(__file__).resolve().parents[3]
RUN=ROOT/'rosc_project/coevolution/round2_alignment_phylogeny_20261124'
KIT=ROOT/'rosc_project/coevolution/toolkit_stage2_20261118/RosC_stage2_package'
BASE=ROOT/'rosc_project/coevolution/round1_homolog_neff_20261116'
sys.path.insert(0,str(KIT))
from alignment_review import read_fasta,correspondence,compare
from analyze_stage2 import neighbors_and_distances
spec=importlib.util.spec_from_file_location('stage1',ROOT/'rosc_project/coevolution/toolkit_v1/RosC_Stage1_Toolkit/rosc_stage1.py')
stage1=importlib.util.module_from_spec(spec);spec.loader.exec_module(stage1)
REF='RosC_REF_BAM35932.1'
AA=set('ACDEFGHIKLMNPQRSTVWY')
def table(p,rows,fields=None):
    if fields is None:fields=list(dict.fromkeys(k for r in rows for k in r))
    with Path(p).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields,delimiter='\t');w.writeheader();w.writerows(rows)
def readtable(p):return list(csv.DictReader(Path(p).open(),delimiter='\t'))
def fasta(p,rows):Path(p).write_text(''.join('>'+i+'\n'+s+'\n' for i,s in rows))
def dump(p,obj):Path(p).write_text(json.dumps(obj,indent=2,ensure_ascii=False)+'\n')

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--all-candidates',action='store_true');args=ap.parse_args()
    bgc=RUN/('bgc_all249' if args.all_candidates else 'bgc_review')
    out=RUN/('evidence_all249' if args.all_candidates else 'evidence');out.mkdir(exist_ok=True)
    old=read_fasta(BASE/'03_msa/RosC_full_MSA.faa');new=read_fasta(RUN/'same250_LINSI.faa');withD=read_fasta(RUN/'with_RosD_LINSI.faa')
    assert len(old)==len(new)==250 and len(withD)==251
    assert set(old)==set(new)
    assert all(old[i].replace('-','')==new[i].replace('-','')==withD[i].replace('-','') for i in old)
    d_ids=set(withD)-set(new);assert len(d_ids)==1 and next(iter(d_ids)).startswith('RosD')
    noD={i:s for i,s in withD.items() if i in new}
    if not (RUN/'alignment_review_RosD_addition').exists():compare(new,noD,REF,RUN/'alignment_review_RosD_addition')
    a=correspondence(old,REF);b=correspondence(new,REF);c=correspondence(noD,REF)
    site=[]; sequence=[]
    diag={r['sequence_id']:r for r in readtable(KIT/'results/tables/candidate_diagnostics.tsv')}
    for pos in range(405):
        both=sum(a[i][pos][0] in AA and b[i][pos][0] in AA for i in a)
        stable=sum(a[i][pos][1] is not None and a[i][pos][1]==b[i][pos][1] for i in a)
        bothgap=sum(a[i][pos][1] is None and b[i][pos][1] is None for i in a)
        changed=250-stable-bothgap
        comparator_changes=sum(b[i][pos][1]!=c[i][pos][1] for i in a)
        site.append(dict(reference_position=pos+1,baseline_occupancy=sum(a[i][pos][0] in AA for i in a)/250,
                         LINSI_occupancy=sum(b[i][pos][0] in AA for i in a)/250,both_observed=both,
                         same_raw_residue=stable,both_gap=bothgap,changed_mapping=changed,
                         stable_among_both_observed=stable/both if both else None,
                         changed_fraction_all250=changed/250,RosD_addition_changed_count=comparator_changes))
    for i in a:
        row=dict(sequence_id=i,accession=diag[i]['accession'],organism=diag[i]['organism'],
            reference_identity_on_frozen_focus=float(diag[i]['reference_identity_on_shared_focus']),
            baseline_L176_aa=a[i][175][0],baseline_L176_raw_index=a[i][175][1],LINSI_L176_aa=b[i][175][0],LINSI_L176_raw_index=b[i][175][1],
            L176_same_raw_residue=a[i][175][1] is not None and a[i][175][1]==b[i][175][1],
            FG160_195_changed_positions=sum(a[i][j][1]!=b[i][j][1] for j in range(159,195)),
            RosD_addition_L176_changed=b[i][175][1]!=c[i][175][1])
        sequence.append(row)
    table(out/'site_mapping_sensitivity.tsv',site);table(out/'sequence_mapping_sensitivity.tsv',sequence)
    # A diagnostic projection uses exactly the frozen QC rules; it is not a
    # curated family and is deliberately excluded from MIp/DCA execution.
    model,mapping,excluded,info=stage1.process_alignment(RUN/'same250_LINSI.faa',BASE/'00_reference/RosC_reference.faa')
    matrix=np.array([list(s) for _,s in model]);neighbors,weights,_=neighbors_and_distances(matrix)
    n2,w2,neff2=stage1.calc_neff(model)
    assert np.array_equal(neighbors,n2) and np.allclose(weights,w2,rtol=0,atol=1e-15)
    diagnostic=out/'LINSI_diagnostic_projection';diagnostic.mkdir(exist_ok=True)
    fasta(diagnostic/'focus_cov70.faa',model);table(diagnostic/'column_map.tsv',mapping)
    table(diagnostic/'exclusion_audit.tsv',excluded,['sequence_id','reason','focus_coverage'])
    table(diagnostic/'sequence_weights.tsv',[dict(sequence_id=i,neighbor_count=int(n),weight=float(w)) for (i,s),n,w in zip(model,neighbors,weights)])
    model_summary=dict(**info,Neff=float(weights.sum()),Neff_per_L=float(weights.sum()/matrix.shape[1]),
                       independent_weight_check=True,sequence_exclusions=len(excluded),
                       scope='alignment sensitivity only; NOT curated; NOT a replacement of frozen Stage 1; no MIp/DCA',
                       L176_model_column=mapping[175]['model_column'],L176_biological_interpretation='HOLD due to unstable residue correspondence')
    dump(diagnostic/'summary.json',model_summary)
    contexts=readtable(bgc/'selected_contexts.tsv');features=readtable(bgc/'neighborhood_CDS.tsv')
    feat={r['protein_key']:r for r in features}
    fields='qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore qcovs'.split()
    rawhits=[];best={}
    for row in csv.DictReader((bgc/'reference_marker_hits.tsv').open(),fieldnames=fields,delimiter='\t'):
        for k in fields[2:]:row[k]=float(row[k])
        row['query_span_percent']=100*(row['qend']-row['qstart']+1)/row['qlen']
        row['subject_span_percent']=100*(row['send']-row['sstart']+1)/row['slen']
        rawhits.append(row);key=(row['qseqid'],row['sseqid'])
        if key not in best or row['bitscore']>best[key]['bitscore']:best[key]=row
    def qualifies(r):
        # A small reference domain embedded in a much larger protein is not
        # counted as an equivalent full-length auxiliary gene. RosAI itself is
        # a partial reference fragment, so its subject coverage is exempt.
        return r and r['evalue']<=1e-20 and r['qcovs']>=70 and r['query_span_percent']>=70 and r['pident']>=25 and (r['qseqid']=='BAM35934.1' or r['subject_span_percent']>=70)
    marker_map={'BAM35928.1':'nucleoside_phosphorylase','BAM35929.1':'ABC_transporter','BAM35930.1':'typeII_thioesterase','BAM35931.1':'aminotransferase',
                'BAM35932.1':'RosC','BAM35933.1':'RosD','BAM35934.1':'RosAI_partial_PKS'}
    annotated=[];selected_hits=[]
    for ctx in contexts:
        cid=ctx['context_id'];proteins=[k for k,r in feat.items() if r['context_id']==cid]
        target=ctx.get('selected_protein_key','')
        if cid=='MIBIG':
            hits=[best[('BAM35932.1',k)] for k in proteins if ('BAM35932.1',k) in best]
            target=max(hits,key=lambda r:r['bitscore'])['sseqid'] if hits else ''
        row=dict(ctx)
        for query,label in marker_map.items():
            hits=[best[(query,k)] for k in proteins if (query,k) in best and qualifies(best[(query,k)])]
            if query=='BAM35933.1':hits=[h for h in hits if h['sseqid']!=target]
            hit=max(hits,key=lambda h:h['bitscore']) if hits else None
            row[label+'_best_protein']=feat[hit['sseqid']]['protein_id'] if hit else ''
            row[label+'_best_pident']=hit['pident'] if hit else ''
            row[label+'_best_qcovs']=hit['qcovs'] if hit else ''
            if hit:selected_hits.append(dict(context_id=cid,marker=label,**hit,**{k:feat[hit['sseqid']][k] for k in ['protein_id','start_1based','end_1based','strand','product']}))
        rosD=[]
        for k in proteins:
            d=best.get(('BAM35933.1',k));cc=best.get(('BAM35932.1',k))
            if k!=target and qualifies(d) and cc and d['bitscore']>1.05*cc['bitscore']:
                rosD.append(feat[k]['protein_id'])
        row['RosD_preferred_neighbor_proteins']=';'.join(rosD)
        row['RosD_preferred_neighbor_count']=len(rosD)
        row['other_reference_marker_types']=sum(bool(row[label+'_best_protein']) for label in ['nucleoside_phosphorylase','ABC_transporter','typeII_thioesterase','aminotransferase'])
        row['context_evidence_tier']='RosD_preferred_and_PKS_fragment_and_other_markers' if rosD and row['RosAI_partial_PKS_best_protein'] and row['other_reference_marker_types']>=2 else 'partial_or_nonspecific_context'
        if cid!='MIBIG' and (ctx.get('CDS_annotation_translation_match')!='True' or ctx.get('CDS_independent_translation_match')!='True'):
            row['context_evidence_tier']='sequence_verification_failed'
        row['functional_assignment']='uncertain; evidence prioritizes manual BGC review, not orthology certification'
        annotated.append(row)
    table(out/'BGC_context_evidence.tsv',annotated);table(out/'reference_marker_best_hits.tsv',selected_hits)
    dump(out/'marker_rules.json',dict(evalue_max=1e-20,pident_min=25,qcovs_min=70,best_HSP_query_span_min_percent=70,
        best_HSP_subject_span_min_percent=70,subject_span_exception='BAM35934.1 RosAI is a partial PKS reference',
        RosD_preference='non-target protein; significant RosD hit; RosD bitscore > 1.05 x RosC bitscore; both hits observed',
        classification='heuristic prioritization only; not proof of substrate specificity or orthology'))
    # Preserve the full queue of 249, including explicitly unreviewed entries.
    byid={r['sequence_id']:r for r in annotated if r['sequence_id']}
    queued={r['sequence_id'] for r in readtable(KIT/'results/tables/BGC_review_all_candidates.tsv')} if args.all_candidates else {r['sequence_id'] for r in readtable(KIT/'results/tables/BGC_review_queue.tsv')[1:]}
    errors=json.loads((bgc/'errors.json').read_text());errors_byid={r['sequence_id']:r['error'] for r in errors if 'sequence_id' in r}
    all_candidates=[]
    for orig in readtable(KIT/'results/tables/BGC_review_all_candidates.tsv'):
        row=dict(orig);hit=byid.get(row['sequence_id'])
        if hit:
            for k in ['assembly_accession','nucleotide_accession','CDS_start','CDS_end','strand','source_URL','reviewer','review_date']:
                row[k]=hit.get(k,'')
            row.update(protein_match=hit['CDS_annotation_translation_match']=='True' and hit['CDS_independent_translation_match']=='True',
                       bgc_status='one_instance_evidence_collected',review_decision='uncertain',
                       neighboring_PKS_evidence=hit['RosAI_partial_PKS_best_protein'],RosD_like_neighbor_evidence=hit['RosD_preferred_neighbor_proteins'],
                       context_evidence_tier=hit['context_evidence_tier'],context_id=hit['context_id'])
        elif row['sequence_id'] in queued:
            reason=errors_byid.get(row['sequence_id'],'evidence_unavailable')
            row.update(bgc_status='IPG_no_genomic_location' if 'No mapped IPG' in reason else 'collection_or_validation_error',
                       review_decision='uncertain',review_date='2026-11-24',collection_error=reason)
        else:row.update(bgc_status='not_reviewed',review_decision='pending')
        all_candidates.append(row)
    table(out/'BGC_review_all_249_updated.tsv',all_candidates)
    stable_ids=[r['sequence_id'] for r in sequence if r['L176_same_raw_residue']]
    dump(out/'L176_stable_IDs.json',stable_ids)
    s176=site[175]
    summary=dict(run_id=RUN.name,sequence_preservation_pass=True,baseline_full_columns=len(next(iter(old.values()))),
        LINSI_full_columns=len(next(iter(new.values()))),with_RosD_full_columns=len(next(iter(withD.values()))),
        L176=s176,L176_LINSI_residue_counts=dict(collections.Counter(b[i][175][0] for i in b)),
        sites_with_any_changed_mapping=sum(r['changed_mapping']>0 for r in site),
        FG160_195_changed_cells=sum(r['changed_mapping'] for r in site[159:195]),FG160_195_total_cells=250*36,
        RosD_addition_L176_changed_count=s176['RosD_addition_changed_count'],diagnostic_projection=model_summary,
        BGC=dict(queue=len(queued),located_candidates=sum(r['context_id']!='MIBIG' for r in contexts),translation_verified=sum(r.get('CDS_independent_translation_match')=='True' for r in contexts),
                 no_genomic_location=[r['accession'] for r in errors if 'No mapped IPG' in r['error']],
                 collection_errors=errors,candidates_without_collection_attempt=249-len(queued),manual_functional_review_pending=249,
                 candidate_windows_touching_contig_ends=sum(r.get('window_touches_left_end')=='True' or r.get('window_touches_right_end')=='True' for r in contexts if r['context_id']!='MIBIG'),
                 high_context_priority=[r['accession'] for r in annotated if r['context_id']!='MIBIG' and r['context_evidence_tier'].startswith('RosD_preferred')]),
        biological_gate='HOLD',MIp_DCA_status='NOT_RUN',frozen_stage1_replaced=False)
    dump(out/'summary.json',summary)
    os.environ['MPLCONFIGDIR']=str(RUN/'logs/matplotlib_cache')
    import matplotlib;matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    figures=RUN/'figures';figures.mkdir(exist_ok=True)
    x=np.arange(160,196);loop=site[159:195]
    fig,axes=plt.subplots(2,1,figsize=(9,6.2),sharex=True)
    axes[0].plot(x,[r['baseline_occupancy']*100 for r in loop],'o-',ms=3,label='Frozen FFT-NS-i',color='#47798c')
    axes[0].plot(x,[r['LINSI_occupancy']*100 for r in loop],'o-',ms=3,label='L-INS-i, identical 250 sequences',color='#c16b35')
    axes[0].axhline(70,color='#777',ls=':',label='Unchanged 70% threshold')
    axes[0].set(ylabel='Observed residues (%)',ylim=(0,105),title='RosC FG-loop sensitivity to alignment method')
    axes[0].legend(fontsize=8,loc='lower right')
    axes[1].bar(x,[r['changed_fraction_all250']*100 for r in loop],color='#985066')
    axes[1].set(xlabel='BAM35932.1 reference residue',ylabel='Changed raw-residue mapping (%)',ylim=(0,100))
    for ax in axes:ax.axvline(176,color='#333',ls='--',lw=.8);ax.spines['top'].set_visible(False);ax.spines['right'].set_visible(False)
    fig.tight_layout();fig.savefig(figures/'FG_loop_alignment_sensitivity.png',dpi=180);plt.close(fig)
    print(json.dumps(summary,indent=2))

if __name__=='__main__':main()
