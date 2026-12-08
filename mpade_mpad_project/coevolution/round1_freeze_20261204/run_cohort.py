"""Evaluate two frozen scopes from committed sources and the completed RefSeq run."""
import argparse
import csv
import gzip
import hashlib
import importlib.util
import json
import re
import shutil
import subprocess
import xml.etree.ElementTree as ET
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
MAIN = BASE/'round1_stage1_01'
UNI = BASE/'supplement_uniprot_20261204'
LIT = BASE.parent/'literature_notes/known_CYP631_controls_20261204'
spec = importlib.util.spec_from_file_location('stage1', BASE/'toolkit_stage1_20261204/mpad_stage1.py')
kit = importlib.util.module_from_spec(spec)
spec.loader.exec_module(kit)


def read_controls():
    records = {}
    for record in (LIT/'literature_locus_records.gp').read_text().split('//'):
        if 'ORIGIN' in record:
            name = re.search(r'^VERSION\s+(\S+)', record, re.M)[1]
            seq = re.sub('[^a-zA-Z]', '', record.split('ORIGIN')[-1]).upper()
            records[name] = seq
    for row in json.loads((LIT/'control_accession_evidence.json').read_text())['records']:
        assert kit.digest(records[row['accession']].encode()) == row['sha256']
    return records


def local_search(run, sequences):
    f = run/'source_pool.faa'
    kit.write_fasta(f, sequences)
    args = ['blastp','-query','query.faa','-subject',f.name,'-evalue','1e-20','-seg','yes',
            '-max_target_seqs',str(len(sequences)),'-dbsize','1000000000000','-outfmt','5']
    with (run/'hits.xml').open('w') as out:
        subprocess.run(args,cwd=run,stdout=out,check=True)
    kit.dump(run/'search.json',dict(command=args,version=subprocess.check_output(['blastp','-version'],text=True)))
    xml=ET.parse(run/'hits.xml')
    assert xml.findtext('BlastOutput_query-def').split()[0]==kit.CORE
    assert xml.findtext('BlastOutput_query-len')=='450' and xml.findtext('BlastOutput_program')=='blastp'
    records={}
    for hit in xml.findall('.//Hit'):
        name=hit.findtext('Hit_def').split()[0]
        if name not in sequences:
            name=hit.findtext('Hit_accession')
        assert name in sequences and name not in records
        hsps=hit.findall('./Hit_hsps/Hsp')
        best=max(hsps,key=lambda h:float(h.findtext('Hsp_bit-score')))
        get=lambda key:int(best.findtext('Hsp_'+key))
        covered=set()
        for h in hsps:
            covered.update(range(int(h.findtext('Hsp_query-from')),1+int(h.findtext('Hsp_query-to'))))
        records[name]=dict(length=int(hit.findtext('Hit_len')),descr=name,identity=get('identity')/get('align-len'),
            qcov=len(covered)/450,span=(get('query-to')-get('query-from')+1)/450,evalue=float(best.findtext('Hsp_evalue')),
            lo=get('hit-from'),hi=get('hit-to'))
    kit.write_fasta(run/'hits.faa',{n:sequences[n] for n in records})
    return records


def prepare_union(run):
    remote=kit.fasta((MAIN/'hits.faa').read_text())
    up=kit.fasta((UNI/'complete_sequences.faa').read_text())
    controls=read_controls()
    pools=[('RefSeq',remote),('UniProt',up),('literature', controls)]
    aliases=defaultdict(list)
    for source, seqs in pools:
        for acc, seq in seqs.items():
            aliases[seq].append((source,acc))
    sequences={}
    alias_rows=[]
    reviews=[]
    evidence_controls={controls['XP_001797041.1'],controls['XP_002339966.1']}
    for seq, links in aliases.items():
        acc=links[0][1]
        sequences[acc]=seq
        for source, alias in links:
            alias_rows.append((acc,source,alias,kit.digest(seq.encode())))
        if seq==up['A0A097ZPE4']:
            reviews.append([acc,'exclude','AndK exact sequence; UniProt A0A097ZPE4; PMID 25216349'])
        elif seq in evidence_controls:
            reviews.append([acc,'include_single','Exact sequence of named CYP631 control; PMID 22544261; repository locus records'])
    kit.table(run/'aliases.tsv',['representative','source','accession','full_sequence_sha256'],alias_rows)
    records=local_search(run,sequences)
    kit.table(run/'review.tsv',['accession','action','evidence'],[r for r in reviews if r[0] in records])
    kit.hits=lambda path: records
    return dict(raw_counts={s:len(x) for s,x in pools},unique_full_sequences=len(sequences),
                local_hits=len(records),reviews_with_no_hit=[r[0] for r in reviews if r[0] not in records])


def prepare_background(run):
    for name in ['hits.faa','hits.xml','search.json']:
        shutil.copyfile(MAIN/name,run/name)
    choose=kit.choose
    def background_quality(hit, seq, domains, action):
        if kit.architecture(domains)=='D_only_candidate' and action!='exclude':
            action='include_single'
        return choose(hit,seq,domains,action)
    kit.choose=background_quality
    return dict(source='500 retrieved RefSeq hits',single_domain_admission='broad fungal P450 background only')


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('cohort',choices=['reviewed_union','fungal_p450_background'])
    args=parser.parse_args()
    run=HERE/args.cohort
    run.mkdir(exist_ok=False)
    for name in ['reference.faa','query.faa','reference.json','repo_commit.txt']:
        shutil.copyfile(MAIN/name,run/name)
    details=prepare_union(run) if args.cohort=='reviewed_union' else prepare_background(run)
    kit.dump(run/'intake.json',details)
    db=run/'active_profiles.hmm.gz'
    profiles=(MAIN/'reference_domain_control/profiles.hmm').read_bytes()
    db.write_bytes(gzip.compress(profiles,mtime=0))
    out=run/'analysis'
    out.mkdir()
    d=kit.analyze(run,db,out)
    d['scope']=args.cohort
    kit.dump(out/'decision.json',d)
    checksum=(out/'SHA256SUMS').read_text().splitlines()
    (out/'SHA256SUMS').write_text(''.join((kit.digest((out/'decision.json').read_bytes())+'  decision.json' if row.split(maxsplit=1)[1]=='decision.json' else row)+'\n' for row in checksum))
    assert (out/'profiles.hmm').read_bytes()==profiles
    print(json.dumps(d,indent=2))
    subprocess.run(['python3',str(BASE/'scripts/audit_model.py'),str(run)],check=True)


if __name__=='__main__':
    main()
