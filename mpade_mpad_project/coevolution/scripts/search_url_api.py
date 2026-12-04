"""Resumable NCBI URL API fallback; retain raw XML2 and normalize for supplied kit."""
import argparse
import hashlib
import json
import re
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path

URL = 'https://blast.ncbi.nlm.nih.gov/Blast.cgi'


def now():
    return datetime.now(timezone.utc).isoformat()


def save(path, obj):
    path.write_text(json.dumps(obj, indent=2) + '\n', encoding='utf-8')


def request(params):
    req = urllib.request.Request(URL, data=urllib.parse.urlencode(params).encode(),
                                 headers={'User-Agent': 'BEEP-MpaD-stage1/1.0'})
    with urllib.request.urlopen(req, timeout=90) as r:
        return r.read()


def normalize(data):
    root = ET.fromstring(data)
    for el in root.iter():
        el.tag = el.tag.split('}')[-1]
    report = root.find('.//Report')
    search = root.find('.//Search')
    if report is None or search is None:
        raise ValueError('Missing report/search in XML2')
    if report.findtext('program') != 'blastp':
        raise ValueError('Expected blastp')
    if report.findtext('./search-target/Target/db') != 'refseq_protein':
        raise ValueError('Unexpected database')
    if int(search.findtext('query-len')) != 450:
        raise ValueError('Unexpected query length')
    if search.findtext('query-title', '').split()[0] != 'MpaD_core_52_501':
        raise ValueError('Unexpected query title')
    out = ET.Element('BlastOutput')
    for tag, value in [('program', 'blastp'), ('version', report.findtext('version')),
                       ('db', 'refseq_protein'), ('query-def', 'MpaD_core_52_501'),
                       ('query-len', '450')]:
        ET.SubElement(out, 'BlastOutput_' + tag).text = value
    iteration = ET.SubElement(ET.SubElement(out, 'BlastOutput_iterations'), 'Iteration')
    hitlist = ET.SubElement(iteration, 'Iteration_hits')
    metadata = []
    for hit in search.findall('./hits/Hit'):
        descriptions = hit.findall('./description/HitDescr')
        d = descriptions[0]
        accession = d.findtext('accession')
        identifier = d.findtext('id', '')
        if not re.search(r'\.\d+$', accession):
            m = re.search(r'\b' + re.escape(accession) + r'\.\d+\b', identifier)
            if not m:
                raise ValueError('Unversioned accession: ' + accession)
            accession = m.group()
        h = ET.SubElement(hitlist, 'Hit')
        for tag, value in [('accession', accession), ('id', identifier),
                           ('def', d.findtext('title', '')), ('len', hit.findtext('len'))]:
            ET.SubElement(h, 'Hit_' + tag).text = value
        hsps = ET.SubElement(h, 'Hit_hsps')
        for source in hit.findall('./hsps/Hsp'):
            dest = ET.SubElement(hsps, 'Hsp')
            for el in source:
                ET.SubElement(dest, 'Hsp_' + el.tag).text = el.text
        metadata.append(dict(accession=accession, length=int(hit.findtext('len')),
                             descriptions=[{e.tag: e.text for e in x} for x in descriptions]))
    stats = search.find('./stat/Statistics')
    return ET.tostring(out, encoding='utf-8', xml_declaration=True), metadata, {
        'server_version': report.findtext('version'),
        'database_statistics': {e.tag: e.text for e in stats} if stats is not None else {},
        'returned_parameters': {e.tag: e.text for e in report.findall('./params/Parameters/*')}}


def main():
    p = argparse.ArgumentParser()
    p.add_argument('action', choices=['submit', 'poll', 'retrieve'])
    p.add_argument('run', type=Path)
    a = p.parse_args()
    run = a.run.resolve()
    folder = run / 'url_api'
    path = folder / 'search_record.json'
    if a.action == 'submit':
        folder.mkdir(exist_ok=False)
        query = (run / 'query.faa').read_text()
        params = dict(CMD='Put', PROGRAM='blastp', DATABASE='refseq_protein', QUERY=query,
                      ENTREZ_QUERY='txid4751[ORGN]', EXPECT='1e-20', HITLIST_SIZE='500',
                      FILTER='mL', MATRIX='BLOSUM62', WORD_SIZE='3', GAPCOSTS='11 1',
                      COMPOSITION_BASED_STATISTICS='2', TOOL='BEEP_MpaD_stage1')
        record = dict(started_utc=now(), endpoint=URL, status='SUBMITTING',
                      parameters={k:v for k,v in params.items() if k!='QUERY'},
                      query_fasta_sha256=hashlib.sha256(query.encode()).hexdigest(),
                      query_sequence_sha256=hashlib.sha256(''.join(query.splitlines()[1:]).encode()).hexdigest())
        save(path, record)
        data = request(params)
        (folder / 'submit_response.html').write_bytes(data)
        m = re.search(rb'RID\s*=\s*([A-Z0-9-]+)', data)
        if not m:
            raise ValueError('No RID; inspect raw response before retrying')
        record.update(RID=m.group(1).decode(), submitted_utc=now(), status='WAITING')
        save(path, record)
    else:
        record = json.loads(path.read_text())
        if a.action == 'poll':
            last = record.get('last_checked_utc', record['submitted_utc'])
            elapsed = (datetime.now(timezone.utc)-datetime.fromisoformat(last)).total_seconds()
            if elapsed < 60:
                print('POLL_NOT_DUE', 60-elapsed)
                return
            data = request(dict(CMD='Get', RID=record['RID'], FORMAT_OBJECT='SearchInfo'))
            stamp = datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')
            (folder / ('poll_' + stamp + '.txt')).write_bytes(data)
            m = re.search(rb'Status=(\w+)', data)
            record.update(last_checked_utc=now(), status=m.group(1).decode() if m else 'UNKNOWN')
            save(path, record)
        else:
            raw = folder / 'result.xml2'
            if not raw.exists():
                raw.write_bytes(request(dict(CMD='Get', RID=record['RID'], FORMAT_TYPE='XML2_S',
                                             DESCRIPTIONS='500', ALIGNMENTS='500')))
            converted, meta, extra = normalize(raw.read_bytes())
            if (run / 'hits.xml').exists():
                raise FileExistsError('hits.xml exists')
            (run / 'hits.xml').write_bytes(converted)
            save(folder / 'hit_metadata.json', meta)
            record.update(extra, status='RETRIEVED', retrieved_utc=now(), hits=len(meta),
                          hit_limit=500, truncated_at_limit=len(meta)>=500,
                          raw_xml2_sha256=hashlib.sha256(raw.read_bytes()).hexdigest(),
                          normalized_xml1_sha256=hashlib.sha256(converted).hexdigest())
            save(path, record)
    print(json.dumps(record, indent=2))


if __name__ == '__main__':
    main()
