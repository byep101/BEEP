"""Join context and functional-comparator evidence without certifying a family."""
from pathlib import Path
from collections import Counter
import csv, datetime as dt, json
from Bio import SeqIO

ROOT = Path(__file__).resolve().parents[3]
RUN = ROOT / 'rosc_project/coevolution/round2_alignment_phylogeny_20261124'


def rows(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter='\t'))


def table(path, records):
    with path.open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(records[0]), delimiter='\t')
        w.writeheader()
        w.writerows(records)


def main():
    out = RUN / 'integrated_review'
    out.mkdir(exist_ok=True)
    context = rows(RUN / 'evidence_all249/BGC_review_all_249_updated.tsv')
    comparison = {r['sequence_id']: r for r in rows(RUN / 'functional_comparator/TylI_comparison_all249.tsv')}
    mapping = {r['sequence_id']: r for r in rows(RUN / 'evidence_all249/sequence_mapping_sensitivity.tsv')}
    diagnostic_weights = {r['sequence_id']: r for r in rows(RUN / 'evidence_all249/LINSI_diagnostic_projection/sequence_weights.tsv')}
    raw = {r.id: str(r.seq) for r in SeqIO.parse(RUN / 'inputs/same250.faa', 'fasta')}
    tyl = str(SeqIO.read(RUN / 'functional_comparator/TylI_AAA21341.1.genpept', 'genbank').seq)
    projected = {r.id: str(r.seq) for r in SeqIO.parse(RUN / 'functional_comparator/TylI_comparator_20261125/tree_input/RosC_RosD_tree_only.faa', 'fasta')}
    combined = []
    for c in context:
        i = c['sequence_id']
        comp = comparison[i]
        priority = c['context_evidence_tier'].startswith('RosD_preferred')
        preference = comp['TylI_vs_RosC_comparison']
        if priority and preference == 'RosC_preferred_over_TylI':
            category = 'priority_context_and_RosC_preference'
            reason = 'Review full locus and gene order first; concordant heuristics do not certify function'
        elif priority and preference == 'TylI_preferred_over_RosC':
            category = 'priority_context_with_TylI_preference'
            reason = 'Resolve macrolide pathway specificity; context markers also occur with TylI-like proteins'
        elif c['bgc_status'] == 'IPG_no_genomic_location':
            category = 'genomic_location_unresolved'
            reason = 'No mapped genomic IPG row; do not infer absence of a cluster'
        else:
            category = 'additional_family_review'
            reason = 'Broader functional references and complete context required'
        renamed = {('frozen_stage1_' + k if k in {'weight', 'neighbor_count', 'reference_identity_on_shared_focus', 'L176_aligned_residue', 'loop_160_195_occupancy'} else k): v for k, v in c.items()}
        combined.append(dict(renamed, **{k: comp[k] for k in ['RosC_bitscore', 'TylI_bitscore', 'RosC_pident', 'TylI_pident', 'TylI_vs_RosC_comparison']},
            LINSI_diagnostic_weight=diagnostic_weights[i]['weight'],
            LINSI_diagnostic_neighbor_count=diagnostic_weights[i]['neighbor_count'],
            baseline_L176_raw_index=mapping[i]['baseline_L176_raw_index'],
            LINSI_L176_raw_index=mapping[i]['LINSI_L176_raw_index'],
            LINSI_L176_aa=mapping[i]['LINSI_L176_aa'],
            L176_same_raw_residue=mapping[i]['L176_same_raw_residue'],
            L176_mapping_note='algorithm-sensitive; not a functional inclusion criterion',
            identical_to_TylI_full_length=raw[i] == tyl,
            identical_to_TylI_tree_projection=projected[i] == projected['TylI_REF_AAA21341.1'],
            integrated_review_category=category, integrated_review_reason=reason,
            functional_assignment='uncertain', curated_inclusion='not_decided'))
    assert len(combined) == len({r['sequence_id'] for r in combined}) == 249
    table(out / 'candidate_evidence_all249.tsv', combined)
    priority = [r for r in combined if r['context_evidence_tier'].startswith('RosD_preferred')]
    table(out / 'priority_context_candidates.tsv', priority)
    # Zero tree distance does not establish full-length sequence identity.
    near = raw['RosC_H000010']
    assert len(near) == len(tyl) == 417
    differences = [dict(position=i+1, TylI=a, candidate=b) for i, (a, b) in enumerate(zip(tyl, near)) if a != b]
    table(out / 'WP_043472376.1_vs_TylI_full_length_differences.tsv', differences)
    result = dict(updated_utc=dt.datetime.now(dt.timezone.utc).isoformat(), candidates=249,
        categories=dict(Counter(r['integrated_review_category'] for r in combined)),
        reference_preferences=dict(Counter(r['TylI_vs_RosC_comparison'] for r in combined)),
        context_priority_count=len(priority),
        context_and_RosC_preference=[r['accession'] for r in combined if r['integrated_review_category'] == 'priority_context_and_RosC_preference'],
        context_but_TylI_preference=[r['accession'] for r in combined if r['integrated_review_category'] == 'priority_context_with_TylI_preference'],
        exact_full_length_TylI_matches=[r['accession'] for r in combined if r['identical_to_TylI_full_length']],
        exact_tree_projection_TylI_matches=[r['accession'] for r in combined if r['identical_to_TylI_tree_projection']],
        WP_043472376_1_full_length_differences=differences,
        functional_assignments_certified=0, manual_functional_review_pending=249,
        biological_gate='HOLD', MIp_DCA_status='NOT_RUN', frozen_stage1_replaced=False,
        conclusion='One close comparator exposes unresolved family scope; all scores and context tiers are prioritization heuristics')
    (out / 'summary.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
