"""Direct MIBiG/reference mapping and strand-normalized pilot neighborhood plot."""
from pathlib import Path
import csv,hashlib,json,os
from Bio import Align,SeqIO
from Bio.Align import substitution_matrices
ROOT=Path(__file__).resolve().parents[3]
RUN=ROOT/'rosc_project/coevolution/round2_alignment_phylogeny_20261124'
OUT=RUN/'evidence'
def rows(p):return list(csv.DictReader(Path(p).open(),delimiter='\t'))
def save(p,data):
    with Path(p).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(data[0]),delimiter='\t');w.writeheader();w.writerows(data)
def main():
    contexts=rows(RUN/'bgc_review/selected_contexts.tsv');hits=rows(OUT/'reference_marker_best_hits.tsv')
    features=rows(RUN/'bgc_review/neighborhood_CDS.tsv')
    proteins={r.id:str(r.seq) for r in SeqIO.parse(RUN/'bgc_review/neighborhood_proteins.faa','fasta')}
    refs={r.id:str(r.seq) for r in SeqIO.parse(RUN/'bgc_review/reference_markers.faa','fasta')}
    aligner=Align.PairwiseAligner();aligner.mode='global';aligner.substitution_matrix=substitution_matrices.load('BLOSUM62')
    aligner.open_gap_score=-10;aligner.extend_gap_score=-.5
    maps=[];summary=[]
    for marker,reference in [('RosC','BAM35932.1'),('RosD','BAM35933.1')]:
        hit=next(h for h in hits if h['context_id']=='MIBIG' and h['marker']==marker)
        r=refs[reference];s=proteins[hit['sseqid']];aln=aligner.align(r,s)[0]
        pairs={}
        for (a,b),(c,d) in zip(aln.aligned[0],aln.aligned[1]):
            assert b-a==d-c
            pairs.update({i:int(c+i-a) for i in range(a,b)})
        for i,aa in enumerate(r):
            j=pairs.get(i)
            maps.append(dict(marker=marker,reference_accession=reference,reference_position=i+1,reference_aa=aa,
                MIBiG_protein_id=hit['protein_id'],MIBiG_protein_position=j+1 if j is not None else '',MIBiG_aa=s[j] if j is not None else '',
                same_amino_acid=j is not None and aa==s[j]))
        identical=sum(r[i]==s[j] for i,j in pairs.items())
        summary.append(dict(marker=marker,reference=reference,reference_length=len(r),MIBiG_protein=hit['protein_id'],MIBiG_protein_length=len(s),
            same_sequence=r==s,aligned_residue_pairs=len(pairs),identical_pairs=identical,mismatch_pairs=len(pairs)-identical,
            reference_positions_without_target=len(r)-len(pairs),target_positions_without_reference=len(s)-len(pairs),
            paired_identity=identical/len(pairs),reference_sequence_sha256=hashlib.sha256(r.encode()).hexdigest(),
            target_sequence_sha256=hashlib.sha256(s.encode()).hexdigest()))
    save(OUT/'MIBiG_reference_residue_mapping.tsv',maps)
    (OUT/'source_split_summary.json').write_text(json.dumps(dict(comparisons=summary,
        method='Global protein alignment, BLOSUM62, gap open -10, gap extend -0.5; deterministic first optimum',
        source_region='CP058322.1:1361829..1422030',reference_locus='AB740326.1',
        conclusion='Related RosC/RosD context, different proteins and genomic sources; retain separate numbering and provenance'),indent=2)+'\n')
    # Figure: absolute genomic order is transformed so RosC points to the right.
    os.environ['MPLCONFIGDIR']=str(RUN/'logs/matplotlib_cache')
    import matplotlib;matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import FancyArrow,Patch
    colors={'RosC':'#b04661','RosD':'#457eac','RosAI_partial_PKS':'#579371','aminotransferase':'#ca9952',
            'typeII_thioesterase':'#8c70a0','ABC_transporter':'#739a9b'}
    labels={'RosC':'RosC','RosD':'RosD','RosAI_partial_PKS':'PKS fragment hit','aminotransferase':'Aminotransferase',
            'typeII_thioesterase':'Type II thioesterase','ABC_transporter':'ABC transporter'}
    refrec=SeqIO.read(ROOT/'rosc_project/data/raw/ncbi/AB740326.1_RosC_RosD_Micromonospora_rosaria_IFO13697.gb','genbank')
    ref_features=[];refmarkers={'BAM35929.1':'ABC_transporter','BAM35930.1':'typeII_thioesterase','BAM35931.1':'aminotransferase','BAM35932.1':'RosC','BAM35933.1':'RosD','BAM35934.1':'RosAI_partial_PKS'}
    for f in refrec.features:
        if f.type=='CDS':ref_features.append(dict(protein_key=f.qualifiers['protein_id'][0],start_1based=int(f.location.start)+1,end_1based=int(f.location.end),strand='+' if f.location.strand==1 else '-'))
    fig,axes=plt.subplots(4,1,figsize=(10,6),sharex=True)
    plotrows=[('REFERENCE','M. rosaria reference | AB740326.1'),('Q01','WP_132399640.1 | Micromonospora sp. KC207'),('Q02','WP_271685481.1 | Streptomyces sp. ACA25'),('MIBIG','MIBiG source | CP058322.1')]
    for ax,(cid,title) in zip(axes,plotrows):
        if cid=='REFERENCE':
            fs=ref_features;mapping=refmarkers;target=next(f for f in fs if f['protein_key']=='BAM35932.1');bounds=(1,len(refrec))
        else:
            fs=[f for f in features if f['context_id']==cid]
            mapping={h['sseqid']:h['marker'] for h in hits if h['context_id']==cid}
            th=next(h for h in hits if h['context_id']==cid and h['marker']=='RosC')
            target=next(f for f in fs if f['protein_key']==th['sseqid'])
            ctx=next(c for c in contexts if c['context_id']==cid);bounds=(int(ctx['window_start']),int(ctx['window_end']))
        center=(int(target['start_1based'])+int(target['end_1based']))/2;orientation=1 if target['strand']=='+' else -1
        lo,hi=sorted((orientation*(v-center)/1000 for v in bounds))
        ax.axhline(0,color='#999',lw=.7,zorder=0)
        for f in fs:
            aa=orientation*(int(f['start_1based'])-center)/1000;bb=orientation*(int(f['end_1based'])-center)/1000
            direction=(1 if f['strand']=='+' else -1)*orientation
            left,right=sorted((aa,bb));start=left if direction==1 else right;end=right if direction==1 else left
            marker=mapping.get(f['protein_key'],'');color=colors.get(marker,'#d9d9d9')
            if right< -6 or left>6:continue
            ax.add_patch(FancyArrow(start,0,end-start,0,width=.22,head_width=.4,head_length=min(.2,abs(end-start)*.35),length_includes_head=True,color=color))
        ax.axvline(0,color='#bbb',ls=':',lw=.8)
        for edge in (lo,hi):
            if -6<edge<6:ax.axvline(edge,color='#333',ls='--',lw=.7)
        ax.set(ylim=(-.6,.6),yticks=[],xlim=(-6,6));ax.set_title(title,fontsize=10,loc='left')
        for spine in ['top','right','left']:ax.spines[spine].set_visible(False)
    axes[-1].set_xlabel('Distance from RosC CDS midpoint (kb); oriented with RosC pointing right')
    fig.legend(handles=[Patch(color=c,label=labels[m]) for m,c in colors.items()],loc='lower center',ncol=3,fontsize=8,bbox_to_anchor=(.5,.005))
    fig.suptitle('Reference-locus homology and gene order\nDashed limits mark available record/window bounds; colors denote homology, not validated function',fontsize=11)
    fig.tight_layout(rect=(0,.09,1,.92));fig.savefig(RUN/'figures/reference_context_comparison.png',dpi=180);plt.close(fig)
    print(json.dumps(summary,indent=2))
if __name__=='__main__':main()
