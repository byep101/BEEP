"""Audit frozen inputs, raw evidence and the completed Stage 2 artifacts."""
from pathlib import Path
from collections import Counter
import argparse, csv, datetime as dt, hashlib, json, math
import numpy as np
from Bio import Phylo, SeqIO

ROOT = Path(__file__).resolve().parents[3]
RUN = ROOT / 'rosc_project/coevolution/round2_alignment_phylogeny_20261124'
BASE = ROOT / 'rosc_project/coevolution/round1_homolog_neff_20261116'
KIT = ROOT / 'rosc_project/coevolution/toolkit_stage2_20261118/RosC_stage2_package'
AA = set('ACDEFGHIKLMNPQRSTVWY')
REF = 'RosC_REF_BAM35932.1'


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def readjson(p):
    return json.loads(p.read_text())


def rows(p):
    with p.open() as f:
        return list(csv.DictReader(f, delimiter='\t'))


def fasta(p):
    seqs = list(SeqIO.parse(p, 'fasta'))
    result = {r.id: str(r.seq) for r in seqs}
    assert len(seqs) == len(result), f'Duplicate ID: {p}'
    return result


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--allow-pending-tree', action='store_true')
    args = ap.parse_args()
    results = []
    def passed(name, **details):
        results.append(dict(check=name, status='PASS', **details))
    provenance = readjson(RUN / 'provenance/input_integrity.json')
    actual = {str(p.relative_to(BASE)): sha(p) for p in BASE.rglob('*') if p.is_file()}
    assert actual == provenance['frozen_stage1'], 'Frozen Stage 1 changed'
    passed('frozen_stage1_unchanged', files=len(actual))
    for r in provenance['package']:
        assert sha(KIT / r['file']) == r['expected']
    passed('original_supplied_package_hashes', files=len(provenance['package']))
    old = fasta(BASE / '03_msa/RosC_full_MSA.faa')
    raw = fasta(RUN / 'inputs/same250.faa')
    new = fasta(RUN / 'same250_LINSI.faa')
    withD = fasta(RUN / 'with_RosD_LINSI.faa')
    sub = RUN / 'functional_comparator/TylI_comparator_20261125'
    withT = fasta(sub / 'LINSI252.faa')
    assert len(old) == len(raw) == len(new) == 250
    assert len(withD) == 251 and len(withT) == 252
    assert set(old) == set(raw) == set(new)
    assert all(old[i].replace('-', '') == raw[i] == new[i].replace('-', '') == withD[i].replace('-', '') == withT[i].replace('-', '') for i in raw)
    d = fasta(BASE / '00_reference/RosD_reference.faa')
    assert set(withD) - set(new) == set(d)
    assert all(withD[i].replace('-', '') == s == withT[i].replace('-', '') for i, s in d.items())
    tyl = str(SeqIO.read(RUN / 'functional_comparator/TylI_AAA21341.1.genpept', 'genbank').seq)
    assert set(withT) - set(withD) == {'TylI_REF_AAA21341.1'}
    assert withT['TylI_REF_AAA21341.1'].replace('-', '') == tyl
    passed('all_raw_sequences_preserved', baseline=250, with_RosD=251, with_TylI=252)
    diag = RUN / 'evidence_all249/LINSI_diagnostic_projection'
    model = fasta(diag / 'focus_cov70.faa')
    cmap = rows(diag / 'column_map.tsv')
    cols = [int(r['full_msa_column']) - 1 for r in cmap if r['status'] == 'retained']
    assert len(cmap) == 405 and len(cols) == 396
    assert model == {i: ''.join(s[c] for c in cols) for i, s in new.items()}
    assert len(set(model.values())) == len(model), 'Exact duplicates in diagnostic model'
    passed('diagnostic_projection_exact', N=250, L=396)
    matrix = np.array([list(s) for s in model.values()])
    valid = np.isin(matrix, list(AA))
    counts = []
    L = matrix.shape[1]
    for n in range(len(matrix)):
        shared = valid & valid[n]
        nshared = shared.sum(axis=1)
        nidentical = ((matrix == matrix[n]) & shared).sum(axis=1)
        counts.append(int(((10*nshared >= 7*L) & (5*nidentical >= 4*nshared)).sum()))
    weights = 1 / np.array(counts, dtype=float)
    recorded = rows(diag / 'sequence_weights.tsv')
    assert [r['sequence_id'] for r in recorded] == list(model)
    assert counts == [int(r['neighbor_count']) for r in recorded]
    assert np.allclose(weights, [float(r['weight']) for r in recorded], rtol=0, atol=1e-15)
    assert abs(weights.sum() - readjson(diag / 'summary.json')['Neff']) < 1e-10
    passed('independent_integer_threshold_Neff', Neff=float(weights.sum()), Neff_per_L=float(weights.sum()/L))
    for aligned, tree_dir, n in [(withD, RUN / 'tree_input', 251), (withT, sub / 'tree_input', 252)]:
        mask = rows(tree_dir / 'tree_column_mask.tsv')
        cols = [int(r['msa_column'])-1 for r in mask if r['retained_tree_only'] == 'True']
        for r in mask:
            occ = sum(s[int(r['msa_column'])-1] in AA for s in aligned.values())/n
            assert abs(occ-float(r['occupancy'])) < 1e-14
            assert (occ >= .7) == (r['retained_tree_only'] == 'True')
        projected = fasta(tree_dir / 'RosC_RosD_tree_only.faa')
        assert projected == {i: ''.join(s[c] for c in cols) for i, s in aligned.items()}
        assert len(cols) == 395
    passed('independent_tree_masks_and_projection', trees=2, L=395)
    # Index-based correspondence: identical amino-acid letters cannot hide a shift.
    def residue_indices(aligned):
        refcols = [n for n, c in enumerate(aligned[REF]) if c != '-']
        answer = {}
        for i, s in aligned.items():
            mapping, number = [], 0
            for c in s:
                if c != '-':
                    number += 1
                mapping.append(number if c != '-' else None)
            answer[i] = [mapping[c] for c in refcols]
        return answer
    oldmap, newmap = residue_indices(old), residue_indices(new)
    sensitivity = rows(RUN / 'evidence_all249/site_mapping_sensitivity.tsv')
    for p, r in enumerate(sensitivity):
        changed = sum(oldmap[i][p] != newmap[i][p] for i in old)
        assert changed == int(r['changed_mapping'])
    assert int(sensitivity[175]['changed_mapping']) == 226
    passed('independent_residue_index_mapping', positions=405, L176_changed=226)
    downloads = readjson(RUN / 'bgc_all249/download_manifest.json')
    for r in downloads:
        assert sha(RUN / 'bgc_all249/raw' / r['file']) == r['sha256'], r['file']
    passed('raw_context_download_hashes', entries=len(downloads))
    contexts = rows(RUN / 'bgc_all249/selected_contexts.tsv')
    candidates = [r for r in contexts if r['context_id'] != 'MIBIG']
    assert len(candidates) == len({r['sequence_id'] for r in candidates}) == 248
    assert all(r['CDS_annotation_translation_match'] == r['CDS_independent_translation_match'] == 'True' for r in candidates)
    assert all(r['candidate_sequence_sha256'] == hashlib.sha256(raw[r['sequence_id']].encode()).hexdigest() for r in candidates)
    for r in candidates:
        record = SeqIO.read(RUN / r['raw_genbank'], 'genbank')
        assert len(record) == int(r['window_end']) - int(r['window_start']) + 1
    passed('candidate_context_ids_and_translation_records', verified=248, unresolved=1)
    integrated = rows(RUN / 'integrated_review/candidate_evidence_all249.tsv')
    assert len(integrated) == 249 and {r['sequence_id'] for r in integrated} == set(raw) - {REF}
    assert all(r['functional_assignment'] == 'uncertain' and r['curated_inclusion'] == 'not_decided' for r in integrated)
    assert Counter(r['TylI_vs_RosC_comparison'] for r in integrated) == {'RosC_preferred_over_TylI':12, 'TylI_preferred_over_RosC':87, 'within_5percent_boundary':150}
    priority = [r for r in integrated if r['context_evidence_tier'].startswith('RosD_preferred')]
    assert len(priority) == 9
    assert sum(r['TylI_vs_RosC_comparison'] == 'TylI_preferred_over_RosC' for r in priority) == 7
    assert not any(r['identical_to_TylI_full_length'] == 'True' for r in integrated)
    passed('integrated_review_complete_without_function_overclaim', candidates=249, context_priority=9, priority_TylI_preferred=7)
    for path, expected in [(RUN / 'phylogeny_fasttree/FastTree_251.nwk', set(withD)), (sub / 'tree252.nwk', set(withT))]:
        tree = Phylo.read(path, 'newick')
        leaves = [t.name for t in tree.get_terminals()]
        assert len(leaves) == len(expected) and set(leaves) == expected
        assert all(c.branch_length is None or math.isfinite(c.branch_length) and c.branch_length >= 0 for c in tree.find_clades())
    passed('exploratory_tree_leaves_and_lengths', trees=2)
    execution = readjson(RUN / 'phylogeny/execution.json')
    complete = execution.get('returncode') == 0
    if complete:
        assert readjson(RUN / 'tree_review/summary.json')['leaf_ids_exact']
        assert sha(RUN / 'tree_input/RosC_RosD_tree_only.faa') == execution['input_sha256']
        for suffix in ['iqtree', 'log', 'treefile', 'contree']:
            assert (RUN / ('phylogeny/RosC_RosD_IQTREE.' + suffix)).stat().st_size > 0
        passed('formal_tree_completed_and_reviewed', N=251, L=395)
    else:
        assert args.allow_pending_tree, 'Formal tree still pending'
        results.append(dict(check='formal_tree_completed_and_reviewed', status='PENDING', execution_status=execution['status']))
    status = 'PASS' if complete else 'PASS_COMPLETED_ARTIFACTS_TREE_PENDING'
    report = dict(status=status, verified_utc=dt.datetime.now(dt.timezone.utc).isoformat(), checks=results,
                  script_sha256=sha(Path(__file__)), biological_gate='HOLD', MIp_DCA_status='NOT_RUN')
    destination = RUN / 'validation'
    destination.mkdir(exist_ok=True)
    (destination / 'validation_summary.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
