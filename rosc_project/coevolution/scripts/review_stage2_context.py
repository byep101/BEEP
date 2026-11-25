"""Collect auditable genomic contexts for the fixed Stage 2 review queue.

One explicitly selected representative locus per protein is a pilot, never a
claim about every genomic occurrence of a WP_ accession or all 249 candidates.
"""
from pathlib import Path
import argparse,csv,datetime as dt,hashlib,io,json,re,shutil,subprocess,sys,time,urllib.parse,urllib.request
from Bio import SeqIO
from Bio.Data import CodonTable
from Bio.SeqFeature import ExactPosition

ROOT=Path(__file__).resolve().parents[3]
RUN=ROOT/'rosc_project/coevolution/round2_alignment_phylogeny_20261124'
KIT=ROOT/'rosc_project/coevolution/toolkit_stage2_20261118/RosC_stage2_package'
OUT=RUN/'bgc_review'
RAW=OUT/'raw'
stamp=lambda:dt.datetime.now(dt.timezone.utc).isoformat()
def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def table(path,rows,fields=None):
    if fields is None: fields=list(dict.fromkeys(k for r in rows for k in r))
    with Path(path).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields,delimiter='\t');w.writeheader();w.writerows(rows)

def translate_feature(feat,genome):
    """Apply GenBank phase, initiation and partial-CDS semantics explicitly."""
    if feat.qualifiers.get('transl_except') or feat.qualifiers.get('exception'):
        raise ValueError('CDS has a translation exception; manual validation required')
    code=int(feat.qualifiers.get('transl_table',['11'])[0])
    phase=int(feat.qualifiers.get('codon_start',['1'])[0])-1
    sequence=feat.extract(genome)[phase:]
    biological_start=feat.location.start if feat.location.strand!= -1 else feat.location.end
    biological_end=feat.location.end if feat.location.strand!= -1 else feat.location.start
    start_complete=type(biological_start) is ExactPosition and phase==0
    end_complete=type(biological_end) is ExactPosition
    metadata=dict(CDS_start_codon=str(sequence[:3]),CDS_codon_start=phase+1,CDS_5prime_complete=start_complete,CDS_3prime_complete=end_complete)
    if start_complete and end_complete:
        translated=str(sequence.translate(table=code,cds=True))
    else:
        usable=sequence[:len(sequence)//3*3]
        translated=str(usable.translate(table=code)).rstrip('*')
        if start_complete and str(sequence[:3]) in CodonTable.unambiguous_dna_by_id[code].start_codons:
            translated='M'+translated[1:]
        if '*' in translated:raise ValueError('Internal stop in partial CDS')
        metadata['CDS_partial_terminal_bases_omitted']=len(sequence)%3
    return translated,metadata

def main():
    global OUT,RAW
    started=stamp();script_hash=sha(__file__)
    ap=argparse.ArgumentParser();ap.add_argument('--all-candidates',action='store_true');args=ap.parse_args()
    if args.all_candidates:
        pilot=OUT
        OUT=RUN/'bgc_all249';RAW=OUT/'raw'
        OUT.mkdir(exist_ok=True);RAW.mkdir(exist_ok=True)
        if not (OUT/'download_manifest.json').exists():
            shutil.copy2(pilot/'download_manifest.json',OUT/'download_manifest.json')
            for p in (pilot/'raw').iterdir():
                if p.is_file():shutil.copy2(p,RAW/p.name)
    OUT.mkdir(exist_ok=True);RAW.mkdir(exist_ok=True)
    manifest_path=OUT/'download_manifest.json'
    manifest=json.loads(manifest_path.read_text()) if manifest_path.exists() else []
    last=[0.]
    def fetch(kind,name,params):
        path=RAW/name
        url='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'+kind+'.fcgi?'+urllib.parse.urlencode(params)
        if path.exists():
            previous=[x for x in manifest if x.get('file')==name and x.get('status')=='saved']
            assert previous and previous[-1]['url']==url and previous[-1]['sha256']==sha(path)
            return path
        for attempt in range(3):
            time.sleep(max(0,.4-(time.monotonic()-last[0])))
            try:
                last[0]=time.monotonic()
                req=urllib.request.Request(url,headers={'User-Agent':'RosC-Stage2-research/1.0'})
                with urllib.request.urlopen(req,timeout=45) as response: data=response.read()
                if not data or b'<ERROR>' in data or data.startswith(b'Error:'):
                    raise ValueError(data[:500].decode(errors='replace'))
                path.write_bytes(data)
                manifest.append(dict(file=name,url=url,downloaded_utc=stamp(),size=len(data),sha256=sha(path),status='saved'))
                manifest_path.write_text(json.dumps(manifest,indent=2)+'\n')
                return path
            except Exception as e:
                manifest.append(dict(file=name,url=url,attempt=attempt+1,error=str(e),time_utc=stamp(),status='error'))
                manifest_path.write_text(json.dumps(manifest,indent=2)+'\n')
                if attempt==2: raise
                time.sleep(2*(attempt+1))
    if args.all_candidates:
        candidates=list(csv.DictReader((KIT/'results/tables/BGC_review_all_candidates.tsv').open(),delimiter='\t'))
    else:
        candidates=list(csv.DictReader((KIT/'results/tables/BGC_review_queue.tsv').open(),delimiter='\t'))[1:]
    sequences={r.id:str(r.seq).replace('-','') for r in SeqIO.parse(RUN/'same250_LINSI.faa','fasta')}
    all_ipg=[]; contexts=[]; features=[]; protein_rows=[]; errors=[]
    reference=SeqIO.read(ROOT/'rosc_project/data/raw/ncbi/AB740326.1_RosC_RosD_Micromonospora_rosaria_IFO13697.gb','genbank')
    reference_markers=[]
    for f in reference.features:
        if f.type=='CDS' and 'translation' in f.qualifiers:
            reference_markers.append((f.qualifiers['protein_id'][0],f.qualifiers['translation'][0]))
    (OUT/'reference_markers.faa').write_text(''.join('>'+i+'\n'+s+'\n' for i,s in reference_markers))
    def context_from_record(rec,meta,window_start,target=None):
        observed_targets=[]
        for k,feat in enumerate(f for f in rec.features if f.type=='CDS'):
            q=feat.qualifiers; seq=q.get('translation',[''])[0].replace(' ','')
            protein_key=meta['context_id']+'_p'+str(k+1).zfill(4)
            start=int(feat.location.start)+window_start;end=int(feat.location.end)+window_start-1
            strand='+' if feat.location.strand==1 else '-'
            product=q.get('product',[''])[0]
            row=dict(context_id=meta['context_id'],protein_key=protein_key,protein_id=q.get('protein_id',[''])[0],
                     nucleotide_accession=meta['nucleotide_accession'],start_1based=start,end_1based=end,strand=strand,
                     location_local=str(feat.location),gene=q.get('gene',[''])[0],locus_tag=q.get('locus_tag',[''])[0],product=product,
                     aa_length=len(seq),translation_present=bool(seq),
                     PKS_annotation_match=bool(re.search(r'polyketide|\bPKS\b|ketosynthase|beta.ketoacyl',product,re.I)),
                     P450_annotation_match=bool(re.search(r'P450|P-450',product,re.I)))
            features.append(row)
            if seq: protein_rows.append((protein_key,seq))
            if target and start==int(target['Start']) and end==int(target['Stop']) and strand==target['Strand']:
                observed_targets.append((feat,seq,row))
        if target:
            meta['target_coordinate_hits']=len(observed_targets)
            if len(observed_targets)==1:
                feat,seq,row=observed_targets[0]
                expected=sequences[meta['sequence_id']]
                meta['selected_CDS_protein_id']=row['protein_id']
                meta['CDS_annotation_translation_match']=seq==expected
                # Complete bacterial CDS translation must apply initiator-codon
                # semantics (e.g. GTG -> initial Met) and validate the stop codon.
                translated,translation_metadata=translate_feature(feat,rec.seq)
                meta.update(translation_metadata)
                meta['CDS_independent_translation_match']=translated==expected
                meta['candidate_sequence_sha256']=hashlib.sha256(expected.encode()).hexdigest()
                meta['selected_protein_key']=row['protein_key']
            else:
                meta['CDS_annotation_translation_match']=False
                meta['CDS_independent_translation_match']=False
        local=[f for f in features if f['context_id']==meta['context_id']]
        meta['CDS_count']=len(local)
        meta['PKS_annotation_count']=sum(f['PKS_annotation_match'] for f in local)
        meta['P450_annotation_count']=sum(f['P450_annotation_match'] for f in local)
        contexts.append(meta)
    for idx,q in enumerate(candidates,1):
        acc=q['accession'];print('CONTEXT',idx,acc,flush=True)
        try:
            ipg=fetch('efetch',acc+'.ipg.tsv',dict(db='protein',id=acc,rettype='ipg',retmode='text'))
            rows=list(csv.DictReader(io.StringIO(ipg.read_text()),delimiter='\t'))
            rows=[r for r in rows if r.get('Nucleotide Accession') and r.get('Start','').isdigit()]
            for r in rows:all_ipg.append(dict(requested_accession=acc,sequence_id=q['sequence_id'],**r))
            # Prefer an exact accession RefSeq row, then other RefSeq identical
            # instances. Tie-break lexically by assembly/nucleotide/coordinates.
            rows.sort(key=lambda r:(r['Protein']!=acc,r['Source']!='RefSeq',r.get('Assembly',''),r['Nucleotide Accession'],int(r['Start'])))
            if not rows:
                fetch('efetch',acc+'.genpept.txt',dict(db='protein',id=acc,rettype='gp',retmode='text'))
                raise ValueError('No mapped IPG genomic instance; GenPept saved for provenance review')
            sel=rows[0];nuc=sel['Nucleotide Accession']
            summary=json.loads(fetch('esummary',nuc+'.summary.json',dict(db='nuccore',id=nuc,retmode='json')).read_text())
            uids=summary.get('result',{}).get('uids',[])
            length=int(summary['result'][uids[0]]['slen']) if uids else None
            start=max(1,int(sel['Start'])-20000)
            requested_end=int(sel['Stop'])+20000
            end=min(length,requested_end) if length is not None else requested_end
            gb=fetch('efetch',f'{acc}__{nuc}__{start}_{end}.gb',dict(db='nuccore',id=nuc,rettype='gbwithparts',retmode='text',seq_start=start,seq_stop=end,strand=1))
            rec=SeqIO.read(gb,'genbank')
            if length is not None:assert len(rec)==end-start+1
            else:
                assert 0<len(rec)<=end-start+1
                end=start+len(rec)-1
            context_id=f'A{idx:03d}' if args.all_candidates else f'Q{idx:02d}'
            meta=dict(context_id=context_id,sequence_id=q['sequence_id'],accession=acc,organism=q['organism'],
                      assembly_accession=sel.get('Assembly',''),nucleotide_accession=nuc,
                      CDS_start=int(sel['Start']),CDS_end=int(sel['Stop']),strand=sel['Strand'],
                      ipg_mapped_instances=len(rows),selected_instance_rule='exact accession then RefSeq then lexical assembly/nucleotide/start',
                      window_start=start,window_end=end,contig_length=length if length is not None else 'ESummary_unindexed',
                      contig_length_source='ESummary' if length is not None else 'EFetch_window_only',requested_window_end=requested_end,
                      window_touches_left_end=start==1,window_touches_right_end=end==length if length is not None else ('True' if end<requested_end else 'unknown'),
                      raw_genbank=str(gb.relative_to(RUN)),source_URL=next(x['url'] for x in reversed(manifest) if x['file']==gb.name and x['status']=='saved'),
                      review_date='2026-11-24',reviewer='Codex automated evidence collection; human review pending',review_decision='uncertain',
                      scope='one representative genomic instance; +/-20 kb is not a BGC boundary')
            context_from_record(rec,meta,start,sel)
            assert meta['CDS_annotation_translation_match'] and meta['CDS_independent_translation_match'], 'Candidate translation mismatch'
        except Exception as e:
            errors.append(dict(sequence_id=q['sequence_id'],accession=acc,error=str(e)))
            print('CONTEXT_ERROR',acc,str(e),flush=True)
        table(OUT/'selected_contexts.tsv',contexts)
        table(OUT/'all_IPG_instances.tsv',all_ipg)
        table(OUT/'neighborhood_CDS.tsv',features)
        (OUT/'errors.json').write_text(json.dumps(errors,indent=2)+'\n')
    # This source is kept separate from the M. rosaria reference locus.
    mibig=json.loads((ROOT/'rosc_project/data/raw/mibig/BGC0002086.3_annotations.json').read_text())
    locus=mibig['loci'][0];nuc=locus['accession'];start=locus['location']['from'];end=locus['location']['to']
    try:
        gb=fetch('efetch',f'MIBiG_BGC0002086.3__{nuc}__{start}_{end}.gb',dict(db='nuccore',id=nuc,rettype='gbwithparts',retmode='text',seq_start=start,seq_stop=end,strand=1))
        rec=SeqIO.read(gb,'genbank');assert len(rec)==end-start+1
        meta=dict(context_id='MIBIG',sequence_id='',accession='BGC0002086.3',organism=mibig['taxonomy']['name'],assembly_accession='',
                  nucleotide_accession=nuc,window_start=start,window_end=end,raw_genbank=str(gb.relative_to(RUN)),
                  source_URL=next(x['url'] for x in reversed(manifest) if x['file']==gb.name and x['status']=='saved'),
                  review_date='2026-11-24',review_decision='source_split_comparison_only',
                  mibig_quality=mibig.get('quality'),scope='MIBiG annotated region; distinct source from AB740326.1')
        context_from_record(rec,meta,start)
    except Exception as e:errors.append(dict(accession='BGC0002086.3',error=str(e)))
    table(OUT/'selected_contexts.tsv',contexts);table(OUT/'neighborhood_CDS.tsv',features)
    (OUT/'neighborhood_proteins.faa').write_text(''.join('>'+i+'\n'+s+'\n' for i,s in protein_rows))
    (OUT/'errors.json').write_text(json.dumps(errors,indent=2)+'\n')
    cmd=['blastp','-query',str(OUT/'reference_markers.faa'),'-subject',str(OUT/'neighborhood_proteins.faa'),'-evalue','1e-5','-max_target_seqs','10000','-num_threads','2','-seg','yes','-outfmt','6 qseqid sseqid pident length qlen slen qstart qend sstart send evalue bitscore qcovs']
    with (OUT/'reference_marker_hits.tsv').open('w') as f,(OUT/'blast.log').open('w') as log:
        result=subprocess.run(cmd,stdout=f,stderr=log)
    assert result.returncode==0
    (OUT/'execution.json').write_text(json.dumps(dict(started_utc=started,completed_utc=stamp(),argv=sys.argv,blast_argv=cmd,returncode=result.returncode,
        script_sha256=script_hash,review_queue_candidates=len(candidates),contexts_collected=len(contexts),errors=errors,
        biological_gate='HOLD',functional_assignments='not certified',independent_translation_required=True),indent=2)+'\n')
    print('COMPLETE',len(contexts),'contexts;',len(errors),'errors',flush=True)

if __name__=='__main__':main()
