"""Audit tree leaves/support and describe unrooted reference neighborhoods."""
from pathlib import Path
import argparse,csv,json,math,re
from Bio import Phylo,SeqIO
ROOT=Path(__file__).resolve().parents[3]
RUN=ROOT/'rosc_project/coevolution/round2_alignment_phylogeny_20261124'
REF='RosC_REF_BAM35932.1'
def rows(p):return list(csv.DictReader(Path(p).open(),delimiter='\t'))
def table(p,records):
    with Path(p).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(records[0]),delimiter='\t');w.writeheader();w.writerows(records)
def branches(tree):
    total={t.name for t in tree.get_terminals()};out={}
    for c in tree.find_clades():
        subset=frozenset(t.name for t in c.get_terminals());other=frozenset(total-subset)
        if min(len(subset),len(other))<2:continue
        key=min((subset,other),key=lambda s:(len(s),tuple(sorted(s))))
        label=str(c.name if c.name is not None else c.confidence if c.confidence is not None else '')
        out[key]=(subset,other,label,c.branch_length)
    return out
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--exploratory',action='store_true');args=ap.parse_args()
    source=RUN/('phylogeny_fasttree/FastTree_251.nwk' if args.exploratory else 'phylogeny/RosC_RosD_IQTREE.treefile')
    tree=Phylo.read(source,'newick');terminals=tree.get_terminals();ids={t.name for t in terminals}
    expected={r.id for r in SeqIO.parse(RUN/'tree_input/RosC_RosD_tree_only.faa','fasta')}
    assert len(terminals)==len(ids)==251 and ids==expected
    assert all(c.branch_length is None or (math.isfinite(c.branch_length) and c.branch_length>=0) for c in tree.find_clades())
    rosD=next(i for i in ids if i.startswith('RosD'))
    b=branches(tree)
    provenance={r['sequence_id']:r for r in rows(RUN/'evidence_all249/BGC_review_all_249_updated.tsv')}
    high={i for i,r in provenance.items() if r.get('context_evidence_tier','').startswith('RosD_preferred')}
    leafrows=[]
    for leaf in terminals:
        p=provenance.get(leaf.name,{})
        leafrows.append(dict(sequence_id=leaf.name,accession=p.get('accession','BAM35932.1' if leaf.name==REF else 'BAM35933.1'),
           organism=p.get('organism','Micromonospora rosaria IFO 13697'),distance_to_RosC=tree.distance(REF,leaf),distance_to_RosD=tree.distance(rosD,leaf),
           context_priority=leaf.name in high,functional_status='reference' if leaf.name in (REF,rosD) else 'uncertain'))
    clusters=[]
    for key,(left,right,label,length) in b.items():
        side=left if REF in left else right
        if rosD in side:continue
        clusters.append(dict(size=len(side),raw_support=label,context_priority_count=len(side&high),
                             members=';'.join(sorted(side)),branch_length=length))
    clusters.sort(key=lambda r:r['size'])
    stable=set(json.loads((RUN/'evidence/L176_stable_IDs.json').read_text()))
    high_with_ref=high|{REF}
    minimal=next((c for c in clusters if high_with_ref<=set(c['members'].split(';'))),None)
    summary=dict(status='EXPLORATORY_COMPLETE' if args.exploratory else 'COMPLETE',N=251,L=395,leaf_ids_exact=True,nontrivial_splits=len(b),
        RosD_included=True,RosD_used_as_validated_outgroup=False,functional_family_certified=False,
        support_type='FastTree SH-like local support [0,1]' if args.exploratory else 'SH-aLRT / UFBoot percentages; 1000 replicates each',
        nearest_to_RosC=sorted((r for r in leafrows if r['sequence_id']!=REF),key=lambda r:r['distance_to_RosC'])[:5],
        nearest_to_RosD=sorted((r for r in leafrows if r['sequence_id']!=rosD),key=lambda r:r['distance_to_RosD'])[:5],
        smallest_split_containing_all_context_priority_and_reference=minimal,
        L176_stable24_is_unrooted_split=any(stable==set(side) for pair in b.values() for side in pair[:2]))
    if not args.exploratory:
        report=(RUN/'phylogeny/RosC_RosD_IQTREE.iqtree').read_text();log=(RUN/'phylogeny/RosC_RosD_IQTREE.log').read_text()
        execution=json.loads((RUN/'phylogeny/execution.json').read_text())
        assert execution.get('returncode')==0 and (RUN/'phylogeny/RosC_RosD_IQTREE.contree').exists()
        model=re.search(r'Best-fit model according to BIC:\s*(\S+)',report)
        if model is None:model=re.search(r'Best-fit model:\s*(\S+)',report)
        assert model,'Missing selected model'
        summary['selected_model_BIC']=model.group(1)
        summary['bootstrap_stop_messages']=[s for s in log.splitlines() if re.search(r'correlation coefficient|UFBoot.*converg|bootstrap.*converg',s,re.I)]
        coefficients=[]
        for line in summary['bootstrap_stop_messages']:
            match=re.search(r'correlation coefficient[^:]*:\s*([0-9.]+)',line,re.I)
            if match:coefficients.append(float(match.group(1)))
        summary['last_bootstrap_correlation']=coefficients[-1] if coefficients else None
        summary['UFBoot_correlation_threshold_0_99_met']=coefficients[-1]>=.99 if coefficients else None
        summary['composition_test_summary']=[s.strip() for s in log.splitlines() if 'sequences failed composition' in s]
        summary['warnings']=[s for s in log.splitlines() if re.search(r'WARNING|not converg|did not converg',s,re.I)]
        fast=Phylo.read(RUN/'phylogeny_fasttree/FastTree_251.nwk','newick');fb=branches(fast)
        shared=len(set(b)&set(fb));rf=len(set(b)^set(fb))
        summary['same_alignment_FastTree_comparison']=dict(shared_splits=shared,IQTREE_splits=len(b),FastTree_splits=len(fb),RF=rf,normalized_RF=rf/(len(b)+len(fb)),
                                                          scope='algorithm/model sensitivity on identical input; not independent biological replication')
    out=RUN/('tree_review_fasttree' if args.exploratory else 'tree_review');out.mkdir(exist_ok=True)
    table(out/'leaf_annotations.tsv',leafrows);table(out/'RosC_unrooted_neighborhoods.tsv',clusters)
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))
if __name__=='__main__':main()
