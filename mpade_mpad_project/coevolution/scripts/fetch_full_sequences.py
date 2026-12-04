"""Resumable NCBI full-sequence retrieval, with exact ID/length checks."""
import argparse
import hashlib
import importlib.util
import json
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location('kit', BASE/'toolkit_stage1_20261204/mpad_stage1.py')
kit = importlib.util.module_from_spec(spec)
spec.loader.exec_module(kit)
URL = 'https://www.ncbi.nlm.nih.gov/sviewer/viewer.fcgi'


def main():
    p = argparse.ArgumentParser()
    p.add_argument('run', type=Path)
    a = p.parse_args()
    run = a.run.resolve()
    control = kit.fasta((run/'sviewer_reference_control.faa').read_text())
    full = kit.fasta((run/'reference.faa').read_text())
    if control != full:
        raise ValueError('NCBI sequence viewer reference control differs')
    records = kit.hits(run/'hits.xml')
    batches = run/'full_sequence_batches'
    batches.mkdir(exist_ok=True)
    ids = list(records)
    all_sequences = {}
    contact_path = BASE/'resources/ncbi_contact.local.json'
    contact = json.loads(contact_path.read_text()) if contact_path.exists() else {}
    endpoint = 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi' if contact.get('email') else URL
    manifest = dict(endpoint=endpoint, method='EFetch POST' if contact.get('email') else 'public sequence viewer GET',
                    contact_email_provided=bool(contact.get('email')), batch_size=40,
                    reference_positive_control='exact sequence and accession match', batches=[])
    for i in range(0,len(ids),40):
        wanted = ids[i:i+40]
        target = batches/f'batch_{i//40+1:03d}.faa'
        params = dict(id=','.join(wanted),db='protein',report='fasta',retmode='text')
        if contact.get('email'):
            params = dict(id=','.join(wanted),db='protein',rettype='fasta',retmode='text',tool='BEEP_MpaD_stage1')
        url = endpoint+'?'+urllib.parse.urlencode(params)
        if not target.exists():
            for attempt in range(3):
                try:
                    req = urllib.request.Request(endpoint,
                        data=urllib.parse.urlencode(dict(params,email=contact['email'])).encode(),
                        headers={'User-Agent':'BEEP-MpaD-stage1/1.0'}) if contact.get('email') else urllib.request.Request(
                        url,headers={'User-Agent':'BEEP-MpaD-stage1/1.0'})
                    with urllib.request.urlopen(req,timeout=90) as r:
                        data = r.read()
                    part = kit.fasta(data.decode())
                    if set(part)!=set(wanted):
                        raise ValueError('Returned IDs differ from requested versions')
                    kit.check_sequences(part,{k:records[k] for k in wanted})
                    temporary = target.with_suffix('.partial')
                    temporary.write_bytes(data)
                    temporary.replace(target)
                    break
                except Exception:
                    if attempt==2:
                        raise
                    time.sleep(2*(attempt+1))
            time.sleep(0.5)
        part = kit.fasta(target.read_text())
        kit.check_sequences(part,{k:records[k] for k in wanted})
        all_sequences.update(part)
        manifest['batches'].append(dict(file=target.name,url=url,records=len(part),
            sha256=hashlib.sha256(target.read_bytes()).hexdigest()))
        print('Validated',len(all_sequences),'/',len(records),flush=True)
    kit.check_sequences(all_sequences,records)
    dest = run/'hits.faa'
    if dest.exists():
        if kit.fasta(dest.read_text())!=all_sequences:
            raise ValueError('Existing hits.faa differs')
    else:
        kit.write_fasta(dest,all_sequences)
    manifest.update(completed_utc=datetime.now(timezone.utc).isoformat(),records=len(records),
        fasta_sha256=hashlib.sha256(dest.read_bytes()).hexdigest(),
        sequence_validation=[dict(accession=k,length=len(s),sha256=hashlib.sha256(s.encode()).hexdigest())
                             for k,s in all_sequences.items()])
    kit.dump(run/'full_sequence_validation.json',manifest)


if __name__ == '__main__':
    main()
