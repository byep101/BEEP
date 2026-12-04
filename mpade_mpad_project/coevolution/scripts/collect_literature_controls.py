"""Retrieve accession-level evidence for two named CYP631 controls in Hansen 2012."""
import hashlib
import json
import re
import urllib.parse
import urllib.request
from pathlib import Path

BASE=Path(__file__).resolve().parents[1]
OUT=BASE.parent/'literature_notes/known_CYP631_controls_20261204'


def main():
    contact=json.loads((BASE/'resources/ncbi_contact.local.json').read_text())
    params=dict(db='protein',id='169607242,160707184,XP_002339966.1',rettype='gp',retmode='text',
                tool='BEEP_MpaD_stage1',email=contact['email'])
    url='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi'
    path=OUT/'literature_locus_records.gp'
    if not path.exists():
        req=urllib.request.Request(url,data=urllib.parse.urlencode(params).encode())
        with urllib.request.urlopen(req,timeout=90) as response:
            path.write_bytes(response.read())
    records=[]
    for block in path.read_text().split('\n//'):
        if 'LOCUS ' not in block:
            continue
        version=re.search(r'^VERSION\s+(\S+)',block,re.M).group(1)
        genes=re.findall(r'/(?:gene|locus_tag|old_locus_tag)="([^"]+)"',block)
        definition=re.search(r'DEFINITION\s+(.+?)(?:\nACCESSION)',block,re.S).group(1)
        seq=re.sub('[^A-Za-z]','',block.split('ORIGIN',1)[1]).upper()
        records.append(dict(accession=version,gene_identifiers=genes,
            definition=' '.join(definition.split()),length=len(seq),sha256=hashlib.sha256(seq.encode()).hexdigest()))
    output=dict(source_article='https://journals.asm.org/doi/10.1128/AEM.07955-11',
        publication_family_assignments={'TSTA_060710':'CYP631B4','SNOG_06679':'CYP631C2'},
        scope='family and locus controls; not a demonstration of identical substrate specificity',
        records=records,raw_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),endpoint=url)
    (OUT/'control_accession_evidence.json').write_text(json.dumps(output,indent=2)+'\n')
    print(json.dumps(output,indent=2))


if __name__=='__main__':
    main()
