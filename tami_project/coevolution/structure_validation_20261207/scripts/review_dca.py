"""Re-run frozen TamI DCA at cap=200 and 0.5/1/2 times coupling regularization.

Does not change the frozen alignment, weights, scores, or binary.
"""
import argparse
import csv
import hashlib
import json
import os
import re
import subprocess
import time
from pathlib import Path

RUN = Path(__file__).resolve().parents[1]
PROJECT = RUN.parents[1]
FROZEN = PROJECT / 'coevolution/round2/TamI_round2_supplemental_search_v1'


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--binary', type=Path, required=True)
    args = parser.parse_args()
    old = json.loads((FROZEN / '07_coevolution/dca/dca_summary.json').read_text(encoding='utf-8-sig'))
    assert sha(args.binary) == old['plmc_binary_sha256']
    prep = FROZEN / '06_final_msa/prepare'
    aln, weights = prep / 'focus_cov70.faa', prep / 'weights.txt'
    assert sha(aln) == old['alignment_sha256']
    assert sha(weights) == old['weights_sha256']
    with (prep / 'column_map.tsv').open(encoding='utf-8-sig') as f:
        mapping = {int(r['model_column']): (int(r['reference_position']), r['reference_aa'])
                   for r in csv.DictReader(f, delimiter='\t') if r['model_column']}
    out = RUN / 'results/dca_review'
    out.mkdir(parents=True, exist_ok=True)
    source = args.binary.parents[1] / 'src'
    provenance = {}
    for rel in ['inference.c', 'include/lbfgs.h', 'lib/lbfgs.c']:
        p = source / rel
        if p.exists():
            target = out / ('source_' + rel.replace('/', '_'))
            target.write_bytes(p.read_bytes())
            provenance[rel] = sha(p)
    (out / 'binary_provenance.json').write_text(json.dumps(dict(binary=str(args.binary),
        sha256=sha(args.binary), source_sha256=provenance), indent=2) + '\n')
    summaries = []
    for label, le in [('lambda_1x_cap200', 76.0), ('lambda_0.5x_cap200', 38.0), ('lambda_2x_cap200', 152.0)]:
        target = out / label
        target.mkdir(exist_ok=True)
        if (target / 'summary.json').exists():
            summaries.append(json.loads((target / 'summary.json').read_text()))
            continue
        coupling = target / 'raw_couplings.txt'
        command = [str(args.binary), '-c', str(coupling), '-f', 'TamI_REF_ADC79647.1',
                   '-g', '-m', '200', '-lh', '0.01', '-le', str(le), '-w', str(weights), '-n', '4', str(aln)]
        (target / 'command.json').write_text(json.dumps(command, indent=2) + '\n')
        print('Starting ' + label, flush=True)
        start = time.monotonic()
        env = dict(os.environ, OMP_NUM_THREADS='4')
        with (target / 'stdout.txt').open('w') as stdout, (target / 'stderr.txt').open('w') as stderr:
            completed = subprocess.run(command, stdout=stdout, stderr=stderr, env=env, check=False)
        log = (target / 'stderr.txt').read_text()
        statuses = re.findall(r'Gradient optimization:\s*([^\r\n]+)', log)
        assert completed.returncode == 0 and coupling.exists(), log[-2000:]
        records = []
        seen = set()
        for line in coupling.read_text().splitlines():
            i, ai, j, aj, _, cn = line.split()
            i, j, cn = int(i), int(j), float(cn)
            assert 1 <= i < j <= 401 and (i, j) not in seen
            assert ai == mapping[i][1] and aj == mapping[j][1]
            assert -float('inf') < cn < float('inf')
            seen.add((i, j))
            records.append(dict(model_i=i, model_j=j, reference_i=mapping[i][0], reference_j=mapping[j][0], cn=cn))
        assert len(records) == 80200
        with (target / 'DCA_pairs.csv').open('w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=list(records[0])); w.writeheader(); w.writerows(records)
        iterations = [line.split() for line in log.splitlines() if re.match(r'^\d+\s+[\d.]+\s+', line)]
        summary = dict(label=label, lambda_h=0.01, lambda_J_effective=le, iterations_cap=200,
                       optimization_status=statuses[-1] if statuses else 'UNKNOWN',
                       optimizer_converged=bool(statuses and statuses[-1] == 'Minimization success'),
                       iterations_completed=int(iterations[-1][0]), final_cond=float(iterations[-1][2]),
                       final_fx=float(iterations[-1][3]), pairs=len(records), returncode=completed.returncode,
                       wall_seconds=time.monotonic()-start, binary_sha256=sha(args.binary),
                       alignment_sha256=sha(aln), weights_sha256=sha(weights), raw_sha256=sha(coupling),
                       parameter_file_requested=False,
                       interpretation='Optimizer/regularization diagnostic; not a replacement of frozen scores')
        (target / 'summary.json').write_text(json.dumps(summary, indent=2)+'\n')
        summaries.append(summary)
        print(json.dumps(summary), flush=True)
    (out / 'run_summaries.json').write_text(json.dumps(summaries, indent=2)+'\n')


if __name__ == '__main__':
    main()
