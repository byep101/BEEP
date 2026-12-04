"""Separate, annotation-selected UniProt sensitivity run using unchanged kit QC.

Only the accession/database-aware XML reader is supplied as an adapter. The raw
local BLAST XML is retained without modifying its database or identifiers.
This is not the pending remote RefSeq cohort.
"""
import csv
import hashlib
import importlib.util
import json
import shutil
import subprocess
import tempfile
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path

BASE=Path(__file__).resolve().parents[1]
RUN=BASE/'supplement_uniprot_20261204'
MAIN=BASE/'round1_stage1_01'
spec=importlib.util.spec_from_file_location('kit',BASE/'toolkit_stage1_20261204/mpad_stage1.py')
kit=importlib.util.module_from_spec(spec);spec.loader.exec_module(kit)


def local_hits(path):
    root=ET.parse(path).getroot()
    assert root.findtext('BlastOutput_program')=='blastp'
    assert root.findtext('BlastOutput_query-def').split()[0]==kit.CORE
    assert root.findtext('BlastOutput_query-len')=='450'
    # BLAST+ 2.12.0 leaves this field empty when -subject is used.
    assert root.findtext('BlastOutput_db') in ('',None)
    expected=json.loads((RUN/'candidate_records.json').read_text())['results']
    ids={r['primaryAccession'] for r in expected}
    with (RUN/'candidate_records.tsv').open() as f:
        annotations={r['Entry']:r for r in csv.DictReader(f,delimiter='\t')}
    result={}
    for hit in root.findall('.//Hit'):
        # BLAST -subject uses accession as supplied in complete_sequences.faa.
        acc=hit.findtext('Hit_accession')
        if acc not in ids:
            acc=hit.findtext('Hit_def').split()[0]
        assert acc in ids and acc not in result
        hsps=hit.findall('./Hit_hsps/Hsp')
        best=max(hsps,key=lambda x:float(x.findtext('Hsp_bit-score')))
        val=lambda key:int(best.findtext('Hsp_'+key))
        covered=set()
        for h in hsps:
            covered.update(range(int(h.findtext('Hsp_query-from')),int(h.findtext('Hsp_query-to'))+1))
        result[acc]=dict(length=int(hit.findtext('Hit_len')),
            descr=annotations[acc]['Protein names']+' ['+annotations[acc]['Organism']+']',
            identity=val('identity')/val('align-len'),qcov=len(covered)/450,
            span=(val('query-to')-val('query-from')+1)/450,evalue=float(best.findtext('Hsp_evalue')),
            lo=val('hit-from'),hi=val('hit-to'))
    return result


def main():
    for name in ['reference.faa','reference.json','query.faa','repo_commit.txt']:
        if not (RUN/name).exists():
            shutil.copy2(MAIN/name,RUN/name)
    argv=['blastp','-query',str(RUN/'query.faa'),'-subject',str(RUN/'complete_sequences.faa'),
          '-evalue','1e-20','-seg','yes','-max_target_seqs','500','-dbsize','1000000000000','-outfmt','5']
    if not (RUN/'hits.xml').exists():
        with (RUN/'hits.xml').open('w') as out,(RUN/'blast.log').open('w') as err:
            subprocess.run(argv,stdout=out,stderr=err,check=True)
    rec=local_hits(RUN/'hits.xml')
    sequences=kit.fasta((RUN/'complete_sequences.faa').read_text())
    kit.write_fasta(RUN/'hits.faa',{k:sequences[k] for k in rec})
    provenance=dict(source='UniProtKB 2026_04; architecture annotation-selected supplementary pool',
        collected_date_JST='2026-12-04',local_blast_command=argv,
        local_blast_version=subprocess.check_output(['blastp','-version'],text=True).splitlines()[0],
        note='Fixed effective database size 1e12 is a declared local search parameter, not measured RefSeq size. Remote RefSeq cohort remains separate.',
        accession_policy='UniProt accessions plus sequence versions in sequence_audit.tsv; no fabricated accession.version suffixes',
        input_pool=len(sequences),local_blast_hits=len(rec),no_hit_at_declared_threshold=sorted(set(sequences)-set(rec)),
        started_utc=datetime.now(timezone.utc).isoformat(),
        adapter_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    kit.dump(RUN/'search.json',provenance)
    # Explicit source adapter; no serialized XML fields or original toolkit files change.
    kit.hits=local_hits
    if not (RUN/'analysis').exists():
        with tempfile.TemporaryDirectory(dir=RUN) as temp:
            out=Path(temp)/'analysis';out.mkdir()
            summary=kit.analyze(RUN,BASE/'resources/pfam37/Pfam-A.hmm.gz',out)
            out.rename(RUN/'analysis')
    else:
        summary=json.loads((RUN/'analysis/decision.json').read_text())
    print(json.dumps(summary,indent=2))


if __name__=='__main__':
    main()
