#!/usr/bin/env python3
"""Prepare the predeclared RosC stable-core exploratory model without editing sources."""
import csv
import json
from pathlib import Path
import numpy as np
from Bio import SeqIO

REF = 'RosC_REF_BAM35932.1'
ABC = '-ACDEFGHIKLMNPQRSTVWY'

def table(path, rows, sep=',', fields=None):
    with Path(path).open('w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=fields or list(rows[0]), delimiter=sep)
        w.writeheader()
        w.writerows(rows)

def read_table(path, sep='\t'):
    with Path(path).open(encoding='utf-8') as f:
        return list(csv.DictReader(f, delimiter=sep))

def weights_for(seqs):
    a = np.array([list(s) for s in seqs])
    n, length = a.shape
    counts = np.zeros(n, dtype=int)
    for i in range(n):
        shared = ((a != '-') & (a[i] != '-')).sum(axis=1)
        identical = ((a == a[i]) & (a != '-') & (a[i] != '-')).sum(axis=1)
        counts[i] = ((10*shared >= 7*length) & (5*identical >= 4*shared)).sum()
    assert (counts > 0).all()
    return 1/counts, counts

def stabilize(ids, seqs, positions):
    ids, seqs, positions = list(ids), list(seqs), list(positions)
    duplicates, events = [], []
    cycle = 0
    while True:
        cycle += 1
        old = (tuple(ids), tuple(positions))
        # Reference wins; otherwise first source FASTA row wins, deterministically.
        order = sorted(range(len(ids)), key=lambda k: (ids[k] != REF, k))
        seen, keep = {}, set()
        for k in order:
            if seqs[k] in seen:
                duplicates.append(dict(sequence_id=ids[k], representative=seen[seqs[k]], cycle=cycle,
                                       reason='identical_final_projection'))
            else:
                seen[seqs[k]] = ids[k]
                keep.add(k)
        ids, seqs = [x for k,x in enumerate(ids) if k in keep], [x for k,x in enumerate(seqs) if k in keep]
        keep = []
        for k, s in enumerate(seqs):
            if 10*sum(c != '-' for c in s) >= 7*len(s):
                keep.append(k)
            else:
                events.append(dict(cycle=cycle, kind='row', identifier=ids[k], reason='coverage_below_0.7'))
        ids, seqs = [ids[k] for k in keep], [seqs[k] for k in keep]
        assert REF in ids and seqs
        a = np.array([list(s) for s in seqs])
        keep_col = 10*(a != '-').sum(axis=0) >= 7*len(seqs)
        for p, ok in zip(positions, keep_col):
            if not ok:
                events.append(dict(cycle=cycle, kind='column', identifier=p, reason='occupancy_below_0.7'))
        assert keep_col.any()
        positions = [p for p, ok in zip(positions, keep_col) if ok]
        seqs = [''.join(a[k, keep_col]) for k in range(len(ids))]
        if old == (tuple(ids), tuple(positions)):
            break
    # Resolve duplicate representatives transitively after later row removals.
    lookup = {d['sequence_id']:d['representative'] for d in duplicates}
    for d in duplicates:
        rep = d['representative']
        while rep in lookup:
            rep = lookup[rep]
        d['representative'] = rep
    return ids, seqs, positions, duplicates, events, cycle

def main():
    root = Path(__file__).resolve().parents[1]
    out, src = root/'input', root/'input/source'
    if (out/'qc.json').exists():
        raise SystemExit('Prepared model exists; validate/resume rather than overwrite')
    rec = list(SeqIO.parse(src/'focus_cov70.faa', 'fasta'))
    ids, seqs = [r.id for r in rec], [str(r.seq).upper() for r in rec]
    assert len(ids) == len(set(ids)) == 250 and {len(s) for s in seqs} == {396}
    assert all(set(s) <= set(ABC) for s in seqs)
    reference = str(next(SeqIO.parse(src/'RosC_reference.faa', 'fasta')).seq)
    assert len(reference) == 405
    cmap, sens = read_table(src/'column_map.tsv'), read_table(src/'site_mapping_sensitivity.tsv')
    assert [int(r['reference_position']) for r in cmap] == list(range(1,406))
    sensitivity = {int(r['reference_position']):r for r in sens}
    masked = {p for p,r in sensitivity.items() if int(r['changed_mapping']) > 0 or int(r['RosD_addition_changed_count']) > 0}
    refrow = seqs[ids.index(REF)]
    columns = [r for r in cmap if r['model_column']]
    assert [int(r['model_column']) for r in columns] == list(range(1,397))
    assert all(refrow[int(r['model_column'])-1] == reference[int(r['reference_position'])-1] == r['reference_aa'] for r in columns)
    selected = [r for r in columns if int(r['reference_position']) not in masked]
    positions = [int(r['reference_position']) for r in selected]
    seqs = [''.join(s[int(r['model_column'])-1] for r in selected) for s in seqs]
    initial_l = len(positions)
    assert len(masked) == 92 and initial_l == 313 and 176 not in positions
    ids, seqs, positions, dups, events, cycles = stabilize(ids, seqs, positions)
    w, counts = weights_for(seqs)
    a = np.array([list(s) for s in seqs])
    with (out/'focus.faa').open('w') as f:
        for name,s in zip(ids,seqs):
            f.write(f'>{name}\n{s}\n')
    np.savetxt(out/'weights.txt', w, fmt='%.17g')
    table(out/'sequence_weights.tsv', [dict(sequence_id=x, weight=float(v), neighbor_count=int(c)) for x,v,c in zip(ids,w,counts)], '\t')
    table(out/'position_map.csv', [dict(model_position=i, ref_position=p, ref_aa=reference[p-1]) for i,p in enumerate(positions,1)])
    table(out/'site_qc.csv', [dict(model_position=i+1, ref_position=p, ref_aa=reference[p-1],
          is_variable=int(len(set(a[:,i])-{'-'})>1), non_gap_fraction=float((a[:,i]!='-').mean())) for i,p in enumerate(positions)])
    table(out/'duplicate_map.tsv', dups, '\t', ['sequence_id','representative','cycle','reason'])
    table(out/'filter_events.tsv', events, '\t', ['cycle','kind','identifier','reason'])
    lookup = {p:i for i,p in enumerate(positions,1)}
    audit=[]
    for row in cmap:
        p=int(row['reference_position']); r=sensitivity[p]
        reason = ('excluded_alignment_uncertainty' if p in masked else
                  'retained' if p in lookup else 'excluded_occupancy')
        audit.append(dict(ref_position=p, ref_aa=reference[p-1], source_model_column=row['model_column'],
          changed_mapping=r['changed_mapping'], RosD_addition_changed_count=r['RosD_addition_changed_count'],
          model_position=lookup.get(p,''), status=reason))
    table(out/'mask_audit.tsv', audit, '\t')
    qc=dict(N=len(ids),L=len(positions),Neff=float(w.sum()),Neff_per_L=float(w.sum()/len(positions)),
            input_N=250,input_L=396,masked_reference_positions=len(masked),masked_source_columns=396-initial_l,
            static_stable_columns=initial_l,duplicates_removed=len(dups),filter_events=len(events),iterations=cycles,
            depth_status='ADEQUATE_PROJECT_HEURISTIC' if w.sum()/len(positions)>=0.3 else 'LOW_DEPTH_EXPLORATORY',
            reference=REF,weight_definition='10*shared>=7*L and 5*identical>=4*shared; include self; w=1/neighbors',
            variable_definition='at least two distinct non-gap amino acids',
            duplicate_policy='reference first; otherwise earliest source FASTA record; iterate to stability')
    (out/'qc.json').write_text(json.dumps(qc,indent=2)+'\n')
    print(json.dumps(qc,indent=2))

if __name__=='__main__':
    main()
