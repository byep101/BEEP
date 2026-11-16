"""Independent checks of frozen output without importing toolkit computation code."""
from pathlib import Path
import argparse
import collections
import csv
import datetime as dt
import hashlib
import json
import math
import statistics
import xml.etree.ElementTree as ET

AA = set('ACDEFGHIKLMNPQRSTVWY')
REF = 'RosC_REF_BAM35932.1'


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def fasta(p):
    rows = []
    for block in p.read_text(encoding='utf-8-sig').split('>')[1:]:
        lines = block.splitlines()
        rows.append((lines[0].split()[0], ''.join(lines[1:]).upper()))
    assert len(rows) == len({r[0] for r in rows}), str(p)
    return rows


def table(p):
    with p.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def write_tsv(p, rows, fields):
    with p.open('w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter='\t')
        w.writeheader()
        w.writerows(rows)


def save(p, obj):
    p.write_text(json.dumps(obj, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--run', type=Path, required=True)
    a = p.parse_args()
    run = a.run.resolve()
    project = Path(__file__).resolve().parents[2]
    raw = project / 'data/raw/ncbi'
    summary = json.loads((run / '05_qc/Neff_QC_summary.json').read_text())
    refaudit = json.loads((run / '00_reference/reference_validation.json').read_text())
    # Preserve the authoritative raw inputs and toolkit hashes.
    raw_checks = {}
    for name, acc in [('RosC', 'BAM35932.1'), ('RosD', 'BAM35933.1')]:
        path = raw / f'{acc}_{name}_Micromonospora_rosaria_IFO13697.fasta'
        raw_checks[str(path.relative_to(project))] = sha(path)
        assert sha(path) == refaudit['references'][name]['source_sha256']
    gbpath = raw / 'AB740326.1_RosC_RosD_Micromonospora_rosaria_IFO13697.gb'
    assert sha(gbpath) == refaudit['references']['RosC']['source_genbank_sha256']
    raw_checks[str(gbpath.relative_to(project))] = sha(gbpath)
    for path, expected in summary['hashes'].items():
        assert sha(run / path) == expected, path
    ref = fasta(run / '02_intake/rosc_ref.faa')[0][1]
    rd = fasta(run / '02_intake/rosd_ref.faa')[0][1]
    full = dict(fasta(run / '03_msa/RosC_full_MSA.faa'))
    model = fasta(run / '04_prepare/focus_cov70.faa')
    mapping = table(run / '04_prepare/column_map.tsv')
    weights = [float(s) for s in (run / '04_prepare/weights.txt').read_text().split()]
    weight_table = table(run / '04_prepare/sequence_weights.tsv')
    excluded = table(run / '05_qc/exclusion_audit.tsv')
    assert len(model) == summary['N'] == len(weights) == len(weight_table)
    assert {len(seq) for _, seq in model} == {summary['L']}
    assert len({seq for _, seq in model}) == len(model)
    assert model[0][0] == REF and full[REF].replace('-', '') == ref
    assert len(mapping) == len(ref) == 405
    retained_map = [r for r in mapping if r['status'] == 'retained']
    assert [int(r['model_column']) for r in retained_map] == list(range(1, summary['L'] + 1))
    assert [int(r['reference_position']) for r in mapping] == list(range(1, 406))
    for pos in (283, 286, 354):
        row = mapping[pos - 1]
        assert row['status'] == 'retained'
        col = int(row['model_column']) - 1
        assert all(seq[col] == ref[pos - 1] for _, seq in model)
    source = dict(fasta(run / '02_intake/screen/rosc_provisional_plus_ref.faa'))
    assert set(source) == set(full)
    for identifier in full:
        assert full[identifier].replace('-', '') == source[identifier], identifier
    for identifier, seq in model:
        assert ''.join(full[identifier][int(r['full_msa_column']) - 1] for r in retained_map) == seq
        assert sum(x in AA for x in seq) / len(seq) >= .7
    for row in mapping:
        fullcol = int(row['full_msa_column']) - 1
        assert full[REF][fullcol] == row['reference_aa']
        occ = sum(full[i][fullcol] in AA for i, _ in model) / len(model)
        assert abs(occ - float(row['final_occupancy'])) < 1e-6
        assert (occ >= .7) == (row['status'] == 'retained')
    # A second implementation uses integer thresholds and coordinate sets.
    # This catches gap-gap agreement and threshold denominator mistakes.
    valid = [{i for i, c in enumerate(s) if c in AA} for _, s in model]
    counts = []
    for i, (_, seq) in enumerate(model):
        count = 1
        for j, (_, other) in enumerate(model):
            if i == j:
                continue
            shared = valid[i] & valid[j]
            same = sum(seq[k] == other[k] for k in shared)
            if 10 * len(shared) >= 7 * summary['L'] and 5 * same >= 4 * len(shared):
                count += 1
        counts.append(count)
    assert all(0 < w <= 1 for w in weights)
    assert [r['sequence_id'] for r in weight_table] == [r[0] for r in model]
    assert counts == [int(r['neighbor_count']) for r in weight_table]
    assert all(abs(w - 1 / n) < 1e-14 for w, n in zip(weights, counts))
    independent_neff = math.fsum(1 / n for n in counts)
    assert math.isclose(math.fsum(weights), summary['Neff'], abs_tol=1e-10)
    assert math.isclose(independent_neff, summary['Neff'], abs_tol=1e-10)
    assert math.isclose(independent_neff / summary['L'], summary['Neff_over_L'], abs_tol=1e-12)
    # Independently audit the raw local BLAST fields and screen classifications.
    fields = 'qseqid sseqid pident length qstart qend evalue bitscore qcovs ppos'.split()
    hits = {}
    for name in ('RosC', 'RosD'):
        allhits = collections.defaultdict(list)
        for line in (run / f'02_intake/screen/{name}_vs_candidates.tsv').read_text().splitlines():
            row = dict(zip(fields, line.split('\t')))
            allhits[row['sseqid']].append(row)
        hits[name] = {k: max(v, key=lambda r: (float(r['bitscore']), -float(r['evalue']))) for k, v in allhits.items()}
    candidates = dict(fasta(run / '02_intake/candidates_unique.faa'))
    intake = table(run / '02_intake/candidate_index.tsv')
    screen = table(run / '02_intake/screen/screen_audit.tsv')
    screen_by_id = {r['candidate_id']: r for r in screen}
    provisional = []
    for identifier, seq in candidates.items():
        c, d = hits['RosC'].get(identifier), hits['RosD'].get(identifier)
        if c is None:
            state = 'exclude_no_RosC_hit'
        else:
            passed = (25 <= float(c['pident']) <= 95 and float(c['evalue']) <= 1e-20
                      and float(c['qcovs']) >= 70 and abs(int(c['qend']) - int(c['qstart'])) + 1 >= .7 * 405
                      and .75 <= len(seq) / 405 <= 1.25 and sum(x not in AA for x in seq) / len(seq) <= .01)
            if not passed:
                state = 'exclude_numeric'
            elif d and float(d['bitscore']) > 1.05 * float(c['bitscore']):
                state = 'review_RosD_preferred'
            elif d and float(c['bitscore']) <= 1.05 * float(d['bitscore']):
                state = 'review_paralog_ambiguous'
            else:
                state = 'retain_provisional_RosC_preferred'
                provisional.append(identifier)
        assert state == screen_by_id[identifier]['status'], identifier
    assert set(full) == {REF, *provisional}
    assert rd not in candidates.values() and ref not in candidates.values()
    # Check the remote CSV's field 13 against the untouched XML positives.
    searchdir = run / '01_search/batch01_clusterednr_actinomycetota'
    xtree = ET.fromstring((searchdir / 'result.xml').read_bytes())
    for el in xtree.iter():
        el.tag = el.tag.split('}')[-1]
    xml_ppos = {}
    for hit in xtree.findall('.//hits/Hit'):
        accession = hit.findtext('./description/HitDescr/accession')
        h = hit.find('./hsps/Hsp')
        xml_ppos[accession] = 100 * int(h.findtext('positive')) / int(h.findtext('align-len'))
    with (searchdir / 'RosC_batch01_hits.csv').open(newline='') as csvfile:
        csv_rows = [row for row in csv.reader(csvfile) if row]
    assert len(csv_rows) == 250
    ppos_matches = 0
    for row in csv_rows:
        acc = row[1]
        key = acc if acc in xml_ppos else acc.rsplit('.', 1)[0]
        if abs(float(row[12]) - xml_ppos[key]) <= .011:
            ppos_matches += 1
    assert ppos_matches == len(csv_rows)
    meta = json.loads((searchdir / 'hit_metadata.json').read_text())
    species = {m['accession']: m['descriptions'][0].get('sciname', '') for m in meta}
    model_ids = {i for i, _ in model}
    merged = []
    genus_counts = collections.Counter()
    for row in intake:
        identifier, acc = row['candidate_id'], row['original_accession']
        key = acc if acc in species else acc.rsplit('.', 1)[0]
        organism = species.get(key, '')
        retained = identifier in model_ids
        if retained:
            genus_counts[organism.split()[0] if organism else 'unknown'] += 1
        merged.append(dict(sequence_id=identifier, accession=acc, organism=organism,
                           sequence_sha256=row['sequence_sha256'], screening_status=screen_by_id[identifier]['status'],
                           in_final_model=retained, source_file=row['source_file']))
    write_tsv(run / '05_qc/candidate_provenance.tsv', merged, list(merged[0]))
    site_rows = []
    for pos in (107, 176, 248, 254, 277, 283, 286, 319, 354):
        m = mapping[pos - 1]
        col = int(m['full_msa_column']) - 1
        dist = collections.Counter(full[identifier][col] for identifier, _ in model)
        weighted = collections.defaultdict(float)
        for (identifier, _), w in zip(model, weights):
            weighted[full[identifier][col]] += w
        site_rows.append(dict(reference_position=pos, reference_aa=ref[pos - 1], model_column=m['model_column'],
                              status=m['status'], occupancy=m['final_occupancy'],
                              same_as_reference=sum(v for k, v in dist.items() if k == ref[pos - 1]),
                              residue_counts=json.dumps(dict(sorted(dist.items()))),
                              weighted_reference_fraction=weighted[ref[pos - 1]] / independent_neff))
    write_tsv(run / '05_qc/benchmark_site_QC.tsv', site_rows, list(site_rows[0]))
    retained_screen = [r for r in screen if r['candidate_id'] in model_ids]
    result = dict(status='PASS', validated_utc=dt.datetime.now(dt.timezone.utc).isoformat(),
                  method='Independent parsing, integer-threshold all-pairs weights, original alignment/BLAST reconstruction',
                  raw_reference_hashes_unchanged=raw_checks, reference_preserved=True,
                  projection_and_occupancy_verified=True, motif_anchors_retained=True,
                  independent_screen_classifications_verified=len(screen),
                  N=len(model), L=summary['L'], independent_Neff=independent_neff,
                  independent_Neff_over_L=independent_neff / summary['L'],
                  weights_sum=math.fsum(weights), weights_count=len(weights),
                  neighbor_count_range=[min(counts), max(counts)], neighbor_median=statistics.median(counts),
                  csv_field13_matches_xml_percent_positives=ppos_matches,
                  csv_field13_used_for_coverage=False, motif_or_coverage_sequence_exclusions=len(excluded),
                  retained_candidates_without_RosD_significant_hit=sum(not r['RosD_bitscore'] for r in retained_screen),
                  retained_RosC_identity_range=[min(float(r['RosC_pident']) for r in retained_screen),
                                               max(float(r['RosC_pident']) for r in retained_screen)],
                  retained_RosC_qcovs_range=[min(float(r['RosC_qcovs']) for r in retained_screen),
                                            max(float(r['RosC_qcovs']) for r in retained_screen)],
                  retained_organism_name_first_tokens=dict(genus_counts.most_common()),
                  organism_grouping_note='First tokens of BLAST organism labels; not a taxonomic-rank assignment. Some labels are family/phylum/unclassified.',
                  filtered_reference_positions=[int(r['reference_position']) for r in mapping if r['status'] != 'retained'],
                  MI_DCA_run=False)
    save(run / '05_qc/independent_validation.json', result)
    print(json.dumps(result, indent=2, ensure_ascii=False))


if __name__ == '__main__':
    main()
