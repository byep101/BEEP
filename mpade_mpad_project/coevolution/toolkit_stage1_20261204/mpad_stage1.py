#!/usr/bin/env python3
"""BEEP MpaD observational stage 1. Python 3.9+, BLAST+, MAFFT, HMMER3."""
import argparse
import csv
import gzip
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

REF = 'DAA35181.1'
CORE = 'MpaD_core_52_501'
START, END = 52, 501
ANCHORS = {364: 'E', 367: 'R', 449: 'C'}
AA = set('ACDEFGHIKLMNPQRSTVWY')
REF_HASH = 'd275edf5ffff309ec4124ed62868a6fa980289ac93f2fc0afcb4184e4a40e205'
MODELS = {'PF00067', 'PF00753'}


def check(ok, message):
    if not ok:
        raise ValueError(message)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def table(path, header, rows):
    with path.open('w', newline='', encoding='utf-8') as out:
        writer = csv.writer(out, delimiter='\t', lineterminator='\n')
        writer.writerow(header)
        writer.writerows(rows)


def dump(path, obj):
    path.write_text(json.dumps(obj, ensure_ascii=False, indent=2) + '\n')


def fasta(text):
    records = {}
    name = None
    for line in text.splitlines():
        if line.startswith('>'):
            name = line[1:].split()[0]
            check(name not in records, f'Duplicate FASTA ID {name}')
            records[name] = []
        elif line.strip():
            check(name is not None, 'FASTA header missing')
            records[name].append(''.join(line.split()).upper())
    seqs = {name: ''.join(chunks) for name, chunks in records.items()}
    check(all(seqs.values()), 'Empty FASTA record')
    return seqs


def write_fasta(path, records):
    with path.open('w') as out:
        for name, seq in records.items():
            out.write(f'>{name}\n')
            for i in range(0, len(seq), 70):
                out.write(seq[i:i + 70] + '\n')


def reference(repo, run):
    raw = repo / 'mpade_mpad_project/data/raw/ncbi'
    def one(acc):
        p, = raw.glob(acc + '_*.fasta')
        return fasta(p.read_text())[acc]
    full = one(REF)
    legacy_e = one('ADY00132.1')
    gb, = raw.glob('BK008023.1_*.gb')
    translation, = re.findall(r'/translation="([^"]+)"', gb.read_text())
    check(''.join(translation.split()) == full, 'GenBank translation differs')
    check(digest(full.encode()) == REF_HASH and len(full) == 853, 'Unexpected reference')
    check(len(one('ADY00131.1')) == 396 and len(legacy_e) == 261
          and full[592:] == legacy_e, 'Legacy source mismatch')
    check(all(full[p - 1] == aa for p, aa in ANCHORS.items()), 'Reference anchor mismatch')
    check(not run.exists(), 'Use a new run directory')
    run.mkdir(parents=True)
    write_fasta(run / 'reference.faa', {REF: full})
    write_fasta(run / 'query.faa', {CORE: full[START - 1:END]})
    dump(run / 'reference.json', dict(accession=REF, full_length=len(full), sha256=REF_HASH,
                                      first=START, last=END, query_sha256=digest(full[START - 1:END].encode()),
                                      anchors=ANCHORS, legacy_e_matches=[593, 853]))


def search(run):
    final = run / 'hits.xml'
    check(not final.exists(), 'hits.xml exists; reuse it or start a new run')
    args = ['blastp', '-remote', '-query', 'query.faa', '-db', 'refseq_protein',
            '-entrez_query', 'txid4751[ORGN]', '-evalue', '1e-20', '-seg', 'yes',
            '-max_target_seqs', '500', '-outfmt', '5']
    dump(run / 'search.json', dict(utc=datetime.now(timezone.utc).isoformat(), command=args,
         blastp=subprocess.check_output(['blastp', '-version'], text=True).splitlines()[0]))
    with (run / 'hits.partial.xml').open('wb') as out, (run / 'search.log').open('wb') as err:
        subprocess.run(args, cwd=run, stdout=out, stderr=err, check=True)
    hits(run / 'hits.partial.xml')
    os.replace(run / 'hits.partial.xml', final)


def hits(path):
    root = ET.parse(path).getroot()
    check(root.tag == 'BlastOutput' and root.findtext('BlastOutput_program') == 'blastp',
          'Expected NCBI BLASTP XML1 (-outfmt 5)')
    it, = root.findall('.//Iteration')
    check(root.findtext('BlastOutput_query-def', '').split()[0] == CORE
          and int(root.findtext('BlastOutput_query-len')) == END - START + 1, 'Incorrect query')
    check('refseq_protein' in root.findtext('BlastOutput_db','').lower(), 'Expected RefSeq Protein')
    result = {}
    for hit in it.findall('./Iteration_hits/Hit'):
        acc = hit.findtext('Hit_accession')
        if not re.search(r'\.\d+$', acc):
            version = re.search(r'\b' + re.escape(acc) + r'\.\d+\b', hit.findtext('Hit_id', ''))
            check(version, f'Cannot resolve version for {acc}')
            acc = version.group()
        hsps = hit.findall('./Hit_hsps/Hsp')
        best = max(hsps, key=lambda h: float(h.findtext('Hsp_bit-score')))
        val = lambda key: int(best.findtext('Hsp_' + key))
        covered = set()
        for h in hsps:
            covered.update(range(int(h.findtext('Hsp_query-from')), int(h.findtext('Hsp_query-to')) + 1))
        check(acc not in result, f'Duplicate hit {acc}')
        result[acc] = dict(length=int(hit.findtext('Hit_len')), descr=hit.findtext('Hit_def', ''),
             identity=val('identity') / val('align-len'), qcov=len(covered) / 450,
             span=(val('query-to') - val('query-from') + 1) / 450,
             evalue=float(best.findtext('Hsp_evalue')), lo=val('hit-from'), hi=val('hit-to'))
    return result


def check_sequences(seqs, records):
    check(set(seqs) == set(records), 'Full FASTA IDs and XML accession.version differ')
    for acc, s in seqs.items():
        check(len(s) == records[acc]['length'], f'Full length differs: {acc}')


def fetch(run, email):
    records = hits(run / 'hits.xml')
    dest = run / 'hits.faa'
    if dest.exists():
        check_sequences(fasta(dest.read_text()), records)
        return
    ids = list(records)
    seqs = {}
    for i in range(0, len(ids), 80):
        fields = dict(db='protein', rettype='fasta', retmode='text', id=','.join(ids[i:i+80]),
                      tool='BEEP_MpaD_stage1', email=email)
        req = urllib.request.Request('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi',
                                     data=urllib.parse.urlencode(fields).encode())
        with urllib.request.urlopen(req, timeout=120) as response:
            part = fasta(response.read().decode())
        check(set(part) == set(ids[i:i+80]), 'EFetch batch ID mismatch; check RefSeq versions')
        seqs.update(part)
        time.sleep(0.4)
    check_sequences(seqs, records)
    write_fasta(run / 'hits.partial.faa', seqs)
    os.replace(run / 'hits.partial.faa', dest)


def extract_profiles(source, dest):
    selected = set()
    with gzip.open(source, 'rb') as inp, dest.open('wb') as out:
        block = []
        acc = None
        for line in inp:
            block.append(line)
            if line.startswith(b'ACC '):
                acc = line.split()[1].decode().split('.')[0]
            if line.strip() == b'//':
                if acc in MODELS:
                    out.writelines(block)
                    selected.add(acc)
                if selected == MODELS:
                    break
                block = []
                acc = None
    check(selected == MODELS, 'Pfam models missing')


def domains(path):
    found = defaultdict(lambda: defaultdict(list))
    for line in path.read_text().splitlines():
        if line.startswith('#') or not line.strip():
            continue
        parts = line.split()
        found[parts[0]][parts[4].split('.')[0]].append((int(parts[19]), int(parts[20])))
    return found


def architecture(dd):
    d, e = dd['PF00067'], dd['PF00753']
    if len(d) == 1 and len(e) == 1 and d[0][1] < e[0][0]:
        return 'fusion'
    if len(d) == 1 and not e:
        return 'D_only_candidate'
    return 'unresolved'


def overrides(path, records):
    if not path.exists():
        return {}
    with path.open() as file:
        rows = list(csv.DictReader(file, delimiter='\t'))
    keep = {}
    for row in rows:
        acc = row['accession']
        action = row['action']
        check(acc in records and acc not in keep and action in {'exclude', 'include_single'}
              and row['evidence'].strip(), f'Invalid review entry {acc}')
        keep[acc] = (action, row['evidence'])
    return keep


def choose(h, seq, dd, action):
    arch = architecture(dd)
    if action == 'exclude':
        return arch, 'excluded_evidence', ''
    if not (0.25 <= h['identity'] <= 0.95 and h['evalue'] <= 1e-20 and
            h['qcov'] >= 0.70 and h['span'] >= 0.70):
        return arch, 'blast_qc', ''
    if '*' in seq or sum(x not in AA for x in seq) > 0.01 * len(seq):
        return arch, 'sequence_qc', ''
    if arch != 'fusion' and not (arch == 'D_only_candidate' and action == 'include_single'):
        return arch, 'unresolved_scope', ''
    d1, d2 = dd['PF00067'][0]
    a, b = h['lo'], h['hi']
    overlap = max(0, min(d2, b) - max(d1, a) + 1)
    if overlap < 0.70 * (b - a + 1):
        return arch, 'hsp_domain_mismatch', ''
    start, end = min(d1, a), max(d2, b)
    if arch == 'fusion':
        end = min(end, dd['PF00753'][0][0] - 1)
    return arch, 'keep', seq[start - 1:end]


def focus(aligned, core):
    check(CORE in aligned and aligned[CORE].replace('-', '') == core, 'MSA reference differs')
    check(len(set(map(len, aligned.values()))) == 1, 'Inconsistent MSA width')
    cols = [j for j, x in enumerate(aligned[CORE]) if x != '-']
    idx = {j: START + k for k, j in enumerate(cols)}
    anchors = {cols[p - START]: a for p, a in ANCHORS.items()}
    clean = {k: ''.join(c if c in AA else '-' for c in s) for k, s in aligned.items()}
    names = [CORE] + sorted(set(clean) - {CORE})
    dropped = {}
    for name in names.copy():
        if any(clean[name][j] != a for j, a in anchors.items()):
            dropped[name] = 'anchor_mismatch'
            names.remove(name)
    use = cols.copy()
    removed = {}
    while use:
        old = (len(use), len(names))
        for name in names.copy():
            if 10 * sum(clean[name][j] != '-' for j in use) < 7 * len(use):
                dropped[name] = 'low_row_coverage'
                names.remove(name)
        for j in use.copy():
            occupancy = sum(clean[n][j] != '-' for n in names) / len(names)
            if occupancy < .70:
                removed[j] = occupancy
                use.remove(j)
        if not use:
            break
        unique = {}
        for n in names.copy():
            projected = ''.join(clean[n][j] for j in use)
            if projected in unique:
                dropped[n] = 'focus_duplicate:' + unique[projected]
                names.remove(n)
            else:
                unique[projected] = n
        if old == (len(use), len(names)):
            break
    model = {n: ''.join(clean[n][j] for j in use) for n in names} if use else {}
    index = {j: i for i, j in enumerate(use, 1)}
    mapping = [(idx[j], j + 1, index.get(j, ''), aligned[CORE][j],
                removed[j] if j in removed else sum(clean[n][j] != '-' for n in names) / len(names),
                'removed' if j in removed else 'kept') for j in cols]
    return model, mapping, dropped


def weights(model):
    seqs = list(model.values())
    length = len(seqs[0])
    neighbors = [1] * len(seqs)
    for i, left in enumerate(seqs):
        for j in range(i):
            shared = identical = 0
            for a, b in zip(left, seqs[j]):
                if a != '-' and b != '-':
                    shared += 1
                    identical += a == b
            if 10 * shared >= 7 * length and 5 * identical >= 4 * shared:
                neighbors[i] += 1
                neighbors[j] += 1
    return neighbors, [1 / n for n in neighbors]


def analyze(run, db, out):
    query = fasta((run / 'query.faa').read_text())[CORE]
    full = fasta((run / 'reference.faa').read_text())[REF]
    check(digest(full.encode()) == REF_HASH and query == full[START-1:END], 'Input reference changed')
    rec = hits(run / 'hits.xml')
    seqs = fasta((run / 'hits.faa').read_text())
    check_sequences(seqs, rec)
    review = overrides(run / 'review.tsv', rec)
    header = ['accession','architecture','screen','annotation','pident','qcov_union','qspan_best',
              'evalue','slen','subject_hsp','P450_envelope','hydrolase_envelope','review_evidence']
    summary = dict(reference=REF, window=[START,END], query_sha256=digest(query.encode()),
                   retrieved=len(rec), scope='MpaD-like P450 core', N=None,L=None,Neff=None,
                   Neff_over_L=None, decision='HOLD', reason='no independent model sequences')
    audit = []
    if rec:
        extract_profiles(db, out / 'profiles.hmm')
        dump(out / 'software.json', dict(
            python=sys.version.split()[0],
            mafft=subprocess.run(['mafft','--version'], capture_output=True, text=True,
                                 check=True).stderr.strip(),
            hmmer=subprocess.check_output(['hmmsearch','-h'], text=True).splitlines()[1],
            pfam_source=db.name, pfam_models_sha256=digest((out/'profiles.hmm').read_bytes())))
        check(REF not in seqs or seqs[REF] == full, 'Reference accession conflict')
        write_fasta(out / 'domain_input.faa', {**seqs, REF:full})
        with (out / 'hmmsearch.log').open('w') as log:
            subprocess.run(['hmmsearch','--cut_ga','--noali','--domtblout',str(out/'domains.tbl'),
                            str(out/'profiles.hmm'),str(out/'domain_input.faa')], stdout=log, check=True)
        dom = domains(out / 'domains.tbl')
        check(architecture(dom[REF]) == 'fusion' and
              all(dom[REF]['PF00067'][0][0] <= p <= dom[REF]['PF00067'][0][1] for p in ANCHORS),
              'Reference domain control failed')
        chosen = {CORE:query}
        unique = {}
        for acc in sorted(rec):
            h = rec[acc]
            action, evidence = review.get(acc, ('',''))
            if acc in {REF, 'ADY00131.1', 'ADY00132.1'}:
                action, evidence = 'exclude', 'reference locus or legacy gene model'
            arch, verdict, segment = choose(h, seqs[acc], dom[acc], action)
            if verdict == 'keep':
                if seqs[acc] in unique:
                    verdict = 'full_duplicate:' + unique[seqs[acc]]
                else:
                    chosen[acc] = segment
                    unique[seqs[acc]] = acc
            audit.append([acc,arch,verdict,h['descr'],h['identity']*100,h['qcov'],h['span'],h['evalue'],
                          h['length'],f"{h['lo']}-{h['hi']}",dom[acc]['PF00067'],dom[acc]['PF00753'],evidence])
        write_fasta(out / 'core_input.faa', chosen)
        summary['admitted_before_msa'] = len(chosen) - 1
        if len(chosen) > 1:
            with (out/'aligned.faa').open('w') as aligned, (out/'mafft.log').open('w') as log:
                subprocess.run(['mafft','--auto','--thread','4',str(out/'core_input.faa')],
                               stdout=aligned, stderr=log, check=True)
            aln = fasta((out/'aligned.faa').read_text())
            check(set(aln)==set(chosen), 'Alignment ID mismatch')
            model, mapping, dropped = focus(aln,query)
            write_fasta(out/'model.faa',model)
            table(out/'columns.tsv',['fusion_position','msa_column','model_column','ref_aa','occupancy','status'],mapping)
            table(out/'row_qc.tsv',['id','status'],((n,dropped.get(n,'kept')) for n in chosen))
            summary.update(N=len(model), L=sum(x[5]=='kept' for x in mapping),
                           final_architecture_counts=dict(Counter(architecture(dom[n]) for n in model if n != CORE)))
            if len(model)>1:
                ns, ws = weights(model)
                neff = math.fsum(ws)
                L = summary['L']
                check(1-1e-10 <= neff <= len(model)+1e-10 and all(n>=1 for n in ns), 'Invalid weights')
                table(out/'weights.tsv',['id','neighbors','weight'],zip(model,ns,ws))
                ratio = neff / L
                missing = set(ANCHORS) - {row[0] for row in mapping if row[5]=='kept'}
                problems = []
                if missing or L < 315:
                    problems.append('short model or missing anchor')
                if ratio < .30:
                    problems.append('Neff/L below 0.30')
                summary.update(Neff=neff,Neff_over_L=ratio,decision='HOLD' if problems else 'GO',
                               reason=', '.join(problems) if problems else 'eligible for exploratory core scoring')
    table(out/'candidates.tsv',header,audit)
    dump(out/'decision.json', summary)
    files = list(out.glob('*')) + [run/n for n in ('reference.json','query.faa','reference.faa','hits.xml','hits.faa','review.tsv','search.json','repo_commit.txt') if (run/n).exists()]
    with (out/'SHA256SUMS').open('w') as output:
        for p in sorted(files):
            rel = p.name if p.parent == out else '../' + p.name
            output.write(f'{digest(p.read_bytes())}  {rel}\n')
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('step', choices=['init','search','fetch','analyze'])
    parser.add_argument('run',type=Path)
    parser.add_argument('--repo',type=Path,default=Path.cwd())
    parser.add_argument('--email',help='contact for NCBI EFetch')
    parser.add_argument('--pfam',type=Path,help='Pfam-A.hmm.gz, release 37.0')
    args = parser.parse_args()
    run = args.run.resolve()
    if args.step == 'init':
        reference(args.repo,run)
    elif args.step == 'search':
        search(run)
    elif args.step == 'fetch':
        check(args.email or (run/'hits.faa').exists(), 'Provide --email or an existing complete hits.faa')
        fetch(run,args.email)
    else:
        check(args.pfam is not None, 'Supply --pfam /path/to/Pfam-A.hmm.gz')
        target = run/'analysis'
        check(not target.exists(),'analysis already exists; use a new run directory')
        with tempfile.TemporaryDirectory(dir=run) as tmp:
            out = Path(tmp)/'analysis'
            out.mkdir()
            result = analyze(run,args.pfam,out)
            os.rename(out,target)
        print(json.dumps(result,indent=2))


if __name__ == '__main__':
    main()
