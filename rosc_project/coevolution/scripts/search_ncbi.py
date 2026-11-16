"""Auditable, resumable one-query NCBI BLAST search; never submit on resume.

Remote results are discovery evidence only. Local dual-reference BLAST supplies QC.
"""
from pathlib import Path
import argparse
import csv
import datetime as dt
import hashlib
import json
import re
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

URL = 'https://blast.ncbi.nlm.nih.gov/Blast.cgi'


def now():
    return dt.datetime.now(dt.timezone.utc).isoformat()


def save(path, obj):
    path.write_text(json.dumps(obj, indent=2, ensure_ascii=False) + '\n', encoding='utf-8')


def request(url, params):
    req = urllib.request.Request(url, data=urllib.parse.urlencode(params).encode(),
                                 headers={'User-Agent': 'BEEP-RosC-stage1/1.0'})
    with urllib.request.urlopen(req, timeout=90) as response:
        return response.read()


def submit(args):
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=False)
    query = Path(args.query).read_text()
    params = dict(CMD='Put', PROGRAM='blastp', DATABASE=args.database, QUERY=query,
                  ENTREZ_QUERY=args.organism, EXPECT='1e-20', HITLIST_SIZE='250',
                  MATRIX='BLOSUM62', WORD_SIZE='3', GAPCOSTS='11 1',
                  COMPOSITION_BASED_STATISTICS='2', FILTER='F', TOOL='BEEP_RosC_stage1')
    record = dict(started_utc=now(), client_date='2026-11-16', parameters=params,
                  endpoint=URL, query_file=str(Path(args.query).resolve()),
                  query_sha256=hashlib.sha256(Path(args.query).read_bytes()).hexdigest(),
                  status='SUBMITTING', email_provided=False)
    save(out / 'search_record.json', record)
    data = request(URL, params)
    (out / 'submit_response.html').write_bytes(data)
    rid = re.search(rb'RID\s*=\s*([A-Z0-9-]+)', data)
    if not rid:
        record['status'] = 'SUBMISSION_FAILED'
        save(out / 'search_record.json', record)
        raise RuntimeError('No RID: inspect submit_response.html')
    record.update(RID=rid.group(1).decode(), submitted_utc=now(), status='WAITING')
    rtoe = re.search(rb'RTOE\s*=\s*(\d+)', data)
    record['RTOE_seconds'] = int(rtoe.group(1)) if rtoe else None
    save(out / 'search_record.json', record)
    print(json.dumps({k: v for k, v in record.items() if k != 'parameters'}, indent=2))


def poll(args):
    out = Path(args.out)
    record = json.loads((out / 'search_record.json').read_text())
    last = record.get('last_checked_utc', record['submitted_utc'])
    elapsed = (dt.datetime.now(dt.timezone.utc) - dt.datetime.fromisoformat(last)).total_seconds()
    if elapsed < 60:
        print('POLL_NOT_DUE', round(60 - elapsed + 1))
        return
    data = request(URL, dict(CMD='Get', RID=record['RID'], FORMAT_OBJECT='SearchInfo'))
    stamp = dt.datetime.now(dt.timezone.utc).strftime('%Y%m%dT%H%M%SZ')
    (out / ('poll_' + stamp + '.txt')).write_bytes(data)
    text = data.decode('utf-8', 'replace')
    status = re.search(r'Status=(\w+)', text)
    record.update(last_checked_utc=now(), status=status.group(1) if status else 'UNKNOWN_RESPONSE')
    record['server_messages'] = [s.strip() for s in text.splitlines()
                                 if any(v in s for v in ('Status=', 'ThereAreHits=', 'Error:', 'Message ID#'))]
    save(out / 'search_record.json', record)
    print(json.dumps({k: v for k, v in record.items() if k != 'parameters'}, indent=2))


def retrieve(args):
    out = Path(args.out)
    record = json.loads((out / 'search_record.json').read_text())
    result = out / 'result.xml'
    if not result.exists():
        result.write_bytes(request(URL, dict(CMD='Get', RID=record['RID'], FORMAT_TYPE='XML2_S',
                                            DESCRIPTIONS='250', ALIGNMENTS='250')))
    tree = ET.fromstring(result.read_bytes())
    for el in tree.iter():
        el.tag = el.tag.split('}')[-1]
    search, report = tree.find('.//Search'), tree.find('.//Report')
    if search is None:
        raise ValueError('Missing Search in raw XML')
    assert int(search.findtext('query-len')) == 405
    meta, hsps = [], []
    for hit in search.findall('./hits/Hit'):
        descr = hit.find('./description/HitDescr')
        acc = descr.findtext('accession')
        match = re.search(r'([A-Z]{1,5}_?\d+\.\d+)', descr.findtext('id', ''))
        if match:
            acc = match.group(1)
        meta.append(dict(accession=acc, length=int(hit.findtext('len')),
                         descriptions=[{e.tag: e.text for e in d} for d in hit.findall('./description/HitDescr')]))
        for h in hit.findall('./hsps/Hsp'):
            hsps.append(dict(accession=acc, **{e.tag: e.text for e in h if e.tag not in ('qseq', 'hseq', 'midline')}))
    save(out / 'hit_metadata.json', meta)
    if hsps:
        with (out / 'parsed_hsps.tsv').open('w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=list(hsps[0]), delimiter='\t')
            w.writeheader()
            w.writerows(hsps)
    record.update(retrieved_utc=now(), unique_hits=len(meta),
                  returned_database=report.findtext('./search-target/Target/db'),
                  server_blast_version=report.findtext('version'),
                  database_statistics={e.tag: e.text for e in search.findall('./stat/Statistics/*')},
                  returned_parameters={e.tag: e.text for e in report.findall('./params/Parameters/*')},
                  result_sha256=hashlib.sha256(result.read_bytes()).hexdigest(), status='RESULT_RETRIEVED')
    save(out / 'search_record.json', record)
    csv_path = out / 'RosC_batch01_hits.csv'
    if not csv_path.exists():
        time.sleep(10)
        csv_path.write_bytes(request(URL, dict(CMD='Get', RID=record['RID'], FORMAT_TYPE='CSV',
                                             ALIGNMENT_VIEW='Tabular', DESCRIPTIONS='250', ALIGNMENTS='250')))
    print(json.dumps({k: v for k, v in record.items() if k != 'parameters'}, indent=2))


def fetch(args):
    out = Path(args.out)
    meta = json.loads((out / 'hit_metadata.json').read_text())
    if not meta:
        raise ValueError('No hits to fetch')
    for i in range(0, len(meta), 50):
        path = out / f'complete_batch_{i // 50 + 1:02d}.fasta'
        if path.exists():
            continue
        data = request('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi',
                       dict(db='protein', id=','.join(m['accession'] for m in meta[i:i+50]),
                            rettype='fasta', retmode='text', tool='BEEP_RosC_stage1'))
        if not data.lstrip().startswith(b'>'):
            (out / 'efetch_error.txt').write_bytes(data)
            raise ValueError('efetch did not return FASTA')
        path.write_bytes(data)
        time.sleep(0.4)
    # Verify full-sequence lengths and versioned IDs before making the intake file.
    records = {}
    for path in sorted(out.glob('complete_batch_*.fasta')):
        for block in path.read_text().split('>')[1:]:
            lines = block.splitlines()
            records[lines[0].split()[0]] = (lines[0], ''.join(lines[1:]).strip())
    validated = []
    for m in meta:
        matches = [a for a in records if a == m['accession'] or a.rsplit('.', 1)[0] == m['accession']]
        if len(matches) != 1:
            raise ValueError(f'Accession missing/ambiguous: {m["accession"]}')
        acc = matches[0]
        header, seq = records[acc]
        if len(seq) != m['length']:
            raise ValueError(f'Full length mismatch: {acc}')
        validated.append(dict(blast_accession=m['accession'], fasta_accession=acc,
                              length=len(seq), sequence_sha256=hashlib.sha256(seq.encode()).hexdigest()))
    combined = out / 'RosC_batch01_complete.fasta'
    if combined.exists():
        raise FileExistsError(combined)
    combined.write_bytes(b''.join(p.read_bytes().rstrip() + b'\n' for p in sorted(out.glob('complete_batch_*.fasta'))))
    save(out / 'full_sequence_validation.json', dict(records=len(records), expected=len(meta), validated=validated))
    record = json.loads((out / 'search_record.json').read_text())
    record.update(status='COMPLETE', complete_fasta_sha256=hashlib.sha256(combined.read_bytes()).hexdigest(),
                  complete_sequences=len(records), completed_utc=now())
    save(out / 'search_record.json', record)
    print('Complete FASTA validated:', len(records))


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('action', choices=['submit', 'poll', 'retrieve', 'fetch'])
    p.add_argument('--out', required=True)
    p.add_argument('--query')
    p.add_argument('--database', default='clustered_nr')
    p.add_argument('--organism', default='txid201174[ORGN]')
    a = p.parse_args()
    globals()[a.action](a)
