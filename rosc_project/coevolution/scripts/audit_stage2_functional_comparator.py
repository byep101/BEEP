"""Add a literature-motivated TylI comparison without changing the main MSA."""
from pathlib import Path
import csv,datetime as dt,hashlib,json,subprocess,urllib.parse,urllib.request
from Bio import SeqIO
ROOT=Path(__file__).resolve().parents[3]
RUN=ROOT/'rosc_project/coevolution/round2_alignment_phylogeny_20261124'
OUT=RUN/'functional_comparator'
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def main():
    OUT.mkdir(exist_ok=True)
    assert not (OUT/'summary.json').exists(),'Completed comparator audit already exists'
    url='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?'+urllib.parse.urlencode(dict(db='protein',id='AAA21341.1',rettype='gp',retmode='text'))
    raw=OUT/'TylI_AAA21341.1.genpept'
    if not raw.exists():
        with urllib.request.urlopen(url,timeout=45) as r:data=r.read()
        raw.write_bytes(data)
    record=SeqIO.read(raw,'genbank')
    assert record.id=='AAA21341.1'
    genes={g for f in record.features for g in f.qualifiers.get('gene',[])}
    # The historical record labels the CDS ORF1, without a gene qualifier.
    # Merson-Davies & Cundliffe 1994 (PMID 7984112) identifies ORF1 as tylI;
    # Anzai et al. 2008 Figure 2 explicitly binds TylI to AAA21341.
    cds=next(f for f in record.features if f.type=='CDS')
    assert cds.qualifiers.get('note')==['ORF1'] and cds.qualifiers.get('coded_by')==['U08223.2:944..2197']
    assert any(r.pubmed_id=='7984112' for r in record.annotations['references'])
    assert 'Streptomyces fradiae' in record.annotations['organism']
    rows=[]
    for name in ['RosC','RosD']:
        ref=SeqIO.read(ROOT/f'rosc_project/coevolution/round1_homolog_neff_20261116/00_reference/{name}_reference.faa','fasta')
        rows.append((name,str(ref.seq)))
    rows.append(('TylI_AAA21341.1',str(record.seq)))
    (OUT/'three_references.faa').write_text(''.join('>'+i+'\n'+s+'\n' for i,s in rows))
    cmd=['blastp','-query',str(OUT/'three_references.faa'),'-subject',str(RUN/'inputs/same250.faa'),'-evalue','1e-5','-max_target_seqs','10000','-num_threads','2','-seg','yes','-outfmt','6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore qcovs']
    with (OUT/'hits.tsv').open('w') as out,(OUT/'blast.log').open('w') as log:
        subprocess.run(cmd,stdout=out,stderr=log,check=True)
    fields='qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore qcovs'.split()
    best={}
    for h in csv.DictReader((OUT/'hits.tsv').open(),fieldnames=fields,delimiter='\t'):
        for k in fields[2:]:h[k]=float(h[k])
        key=h['qseqid'],h['sseqid']
        if key not in best or h['bitscore']>best[key]['bitscore']:best[key]=h
    output=[]
    candidates=list(csv.DictReader((RUN/'evidence_all249/BGC_review_all_249_updated.tsv').open(),delimiter='\t'))
    for c in candidates:
        i=c['sequence_id'];a=best.get(('RosC',i));b=best.get(('TylI_AAA21341.1',i))
        eligible=lambda h:h and h['evalue']<=1e-20 and h['qcovs']>=70 and (h['qend']-h['qstart']+1)/h['qlen']>=.7
        if not eligible(a) or not eligible(b):status='not_comparable'
        elif a['bitscore']>1.05*b['bitscore']:status='RosC_preferred_over_TylI'
        elif b['bitscore']>1.05*a['bitscore']:status='TylI_preferred_over_RosC'
        else:status='within_5percent_boundary'
        output.append(dict(sequence_id=i,accession=c['accession'],RosC_bitscore=a['bitscore'] if a else '',TylI_bitscore=b['bitscore'] if b else '',
            RosC_pident=a['pident'] if a else '',TylI_pident=b['pident'] if b else '',TylI_qcovs=b['qcovs'] if b else '',
            TylI_vs_RosC_comparison=status,context_evidence_tier=c.get('context_evidence_tier',''),
            interpretation='reference preference only; not functional assignment or automatic exclusion'))
    with (OUT/'TylI_comparison_all249.tsv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(output[0]),delimiter='\t');w.writeheader();w.writerows(output)
    from collections import Counter
    counts=dict(Counter(r['TylI_vs_RosC_comparison'] for r in output))
    manifest=dict(retrieved_utc=dt.datetime.now(dt.timezone.utc).isoformat(),source_URL=url,source_sha256=sha(raw),record_id=record.id,
        gene=sorted(genes),length=len(record),organism=record.annotations['organism'],blast_argv=cmd,
        functional_context_source='https://pmc.ncbi.nlm.nih.gov/articles/PMC3591866/',
        accession_name_source='https://pmc.ncbi.nlm.nih.gov/articles/PMC2774819/#F2',
        original_gene_assignment_source='https://pubmed.ncbi.nlm.nih.gov/7984112/',
        cross_reactivity_source='https://pubmed.ncbi.nlm.nih.gov/28582504/',
        note='TylI is a related macrolide-pathway comparator with overlapping chemistry, not a universally inactive negative control',
        primary_251_tree_contains_TylI=False,primary_coevolution_inputs_changed=False,counts=counts,
        priority_candidates=[r for r in output if r['context_evidence_tier'].startswith('RosD_preferred')])
    (OUT/'summary.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print(json.dumps(manifest,indent=2))
if __name__=='__main__':main()
