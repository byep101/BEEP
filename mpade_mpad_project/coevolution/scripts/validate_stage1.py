"""Independent audit of real stage-1 outputs; does not import analysis functions."""
import csv
import hashlib
import json
import math
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
RUN = BASE/'round1_stage1_01'
OUT = RUN/'analysis'
ANCHORS = {364:'E',367:'R',449:'C'}
AA = set('ACDEFGHIKLMNPQRSTVWY')


def fasta(path):
    records = {}
    name = None
    for line in path.read_text().splitlines():
        if line.startswith('>'):
            name = line[1:].split()[0]
            assert name not in records
            records[name] = ''
        elif line.strip():
            assert name is not None
            records[name] += line.strip()
    return records


def tsv(path):
    with path.open(newline='') as f:
        return list(csv.DictReader(f,delimiter='\t'))


def main():
    checks = []
    source = json.loads((BASE/'toolkit_stage1_20261204/source.json').read_text())
    for name,expected in source['files'].items():
        actual = hashlib.sha256((BASE/'toolkit_stage1_20261204'/name).read_bytes()).hexdigest()
        assert expected==actual,name
    assert hashlib.sha256((BASE/'toolkit_stage1_20261204/source.zip').read_bytes()).hexdigest()==source['zip_sha256']
    checks.append('supplied toolkit and ZIP are unchanged')
    for line in (OUT/'SHA256SUMS').read_text().splitlines():
        expected,relative = line.split(maxsplit=1)
        assert hashlib.sha256((OUT/relative).read_bytes()).hexdigest()==expected,relative
    checks.append('all supplied-analysis SHA256SUMS match')
    control=json.loads((RUN/'reference_domain_control/result.json').read_text())
    assert control['architecture']=='fusion' and control['all_anchors_inside_P450']
    assert (RUN/'reference_domain_control/profiles.hmm').read_bytes()==(OUT/'profiles.hmm').read_bytes()
    checks.append('reference Pfam domain control passes with exactly the same fixed profiles')
    xml = ET.fromstring((RUN/'url_api/result.xml2').read_bytes())
    for element in xml.iter():
        element.tag=element.tag.split('}')[-1]
    search=xml.find('.//Search')
    raw_hits=search.findall('./hits/Hit')
    normalized=ET.parse(RUN/'hits.xml').findall('.//Hit')
    assert len(raw_hits)==len(normalized)
    for raw,converted in zip(raw_hits,normalized):
        assert raw.findtext('len')==converted.findtext('Hit_len')
        hsps=raw.findall('./hsps/Hsp')
        hsps2=converted.findall('./Hit_hsps/Hsp')
        assert len(hsps)==len(hsps2)
        for h,h2 in zip(hsps,hsps2):
            for tag in ('identity','align-len','query-from','query-to','hit-from','hit-to','evalue','bit-score','qseq','hseq'):
                assert h.findtext(tag)==h2.findtext('Hsp_'+tag),tag
    meta=json.loads((RUN/'url_api/hit_metadata.json').read_text())
    seqs=fasta(RUN/'hits.faa')
    assert set(seqs)=={r['accession'] for r in meta}
    assert all(len(seqs[r['accession']])==r['length'] for r in meta)
    checks.append('all raw XML2 HSPs survive normalization; complete FASTA IDs/lengths match')
    ref=fasta(RUN/'reference.faa')['DAA35181.1']
    query=fasta(RUN/'query.faa')['MpaD_core_52_501']
    assert len(ref)==853 and query==ref[51:501]
    assert hashlib.sha256(ref.encode()).hexdigest()=='d275edf5ffff309ec4124ed62868a6fa980289ac93f2fc0afcb4184e4a40e205'
    assert all(ref[p-1]==aa for p,aa in ANCHORS.items())
    decision=json.loads((OUT/'decision.json').read_text())
    rows=tsv(OUT/'candidates.tsv')
    assert len(rows)==len(meta)==decision['retrieved']
    result=dict(status='PASS',checks=checks,retrieved=len(rows),
                architecture_counts=dict(Counter(r['architecture'] for r in rows)),
                screen_counts=dict(Counter(r['screen'].split(':')[0] for r in rows)))
    if (OUT/'model.faa').exists():
        model=fasta(OUT/'model.faa')
        N=len(model)
        L=decision['L']
        columns=tsv(OUT/'columns.tsv')
        assert len(columns)==450 and [int(c['fusion_position']) for c in columns]==list(range(52,502))
        kept=[c for c in columns if c['status']=='kept']
        assert len(kept)==L and N==decision['N']
        assert [int(c['model_column']) for c in kept]==list(range(1,L+1))
        assert len(set(model.values()))==N
        assert all(len(s)==L and set(s)<=AA|{'-'} for s in model.values())
        for row in kept:
            j=int(row['model_column'])-1
            pos=int(row['fusion_position'])
            assert model['MpaD_core_52_501'][j]==ref[pos-1]
            occupancy=sum(s[j]!='-' for s in model.values())/N
            assert occupancy>=.7 and abs(occupancy-float(row['occupancy']))<1e-12
        for s in model.values():
            assert sum(c in AA for c in s)>=.7*L-1e-10
            for pos,aa in ANCHORS.items():
                j=next(int(c['model_column'])-1 for c in kept if int(c['fusion_position'])==pos)
                assert s[j]==aa
        aligned=fasta(OUT/'aligned.faa')
        for name,s in model.items():
            expected=''.join(aligned[name][int(c['msa_column'])-1] for c in kept)
            expected=''.join(c if c in AA else '-' for c in expected)
            assert s==expected
        checks.append('N/L, reference projection, unique rows, coverage, occupancy, and all anchors pass')
        if N>1:
            neighbors={name:1 for name in model}
            items=list(model.items())
            for i,(left_name,left) in enumerate(items):
                for right_name,right in items[:i]:
                    common=[(a,b) for a,b in zip(left,right) if a in AA and b in AA]
                    if len(common)>=.7*L-1e-10 and sum(a==b for a,b in common)>=.8*len(common)-1e-10:
                        neighbors[left_name]+=1;neighbors[right_name]+=1
            weights=tsv(OUT/'weights.tsv')
            assert [r['id'] for r in weights]==list(model)
            for row in weights:
                assert int(row['neighbors'])==neighbors[row['id']]
                assert abs(float(row['weight'])-1/neighbors[row['id']])<1e-12
            neff=math.fsum(1/x for x in neighbors.values())
            assert 1<=neff<=N
            assert abs(neff-decision['Neff'])<1e-10
            assert abs(neff/L-decision['Neff_over_L'])<1e-12
            expected='GO' if L>=315 and neff/L>=.30 else 'HOLD'
            assert decision['decision']==expected
            checks.append('neighbor graph, individual weights, Neff, ratio and GO/HOLD independently recomputed')
            result.update(N=N,L=L,Neff=neff,Neff_over_L=neff/L,decision=expected)
    (RUN/'independent_validation.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))


if __name__=='__main__':
    main()
