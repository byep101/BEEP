import csv
import importlib.util
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location('rosc_stage1', ROOT / 'rosc_stage1.py')
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)
rc = m.one_reference(ROOT / 'RosC_BAM35932.1.fasta','RosC',405,m.ANCHORS)
rd = m.one_reference(ROOT / 'RosD_BAM35933.1.fasta','RosD',403)
assert rc[106] == 'P' and rc[175]=='L' and rc[247]=='S' and rc[353]=='C'
assert rc[282:286]=='ETLR'

def mutate(seq, p, aa):
    return seq[:p-1]+aa+seq[p:]
a = mutate(rc, 100, 'A' if rc[99] != 'A' else 'V')
b = mutate(rc, 120, 'V' if rc[119] != 'V' else 'A')
c = mutate(rc, 354, 'A')
with tempfile.TemporaryDirectory() as td:
    d=Path(td)
    user_input=d/'input.faa'
    m.write_fasta(user_input, [('ref_dup',rc),('rosd_exact',rd),('candA',a),('candB',b),('duplicateA',a)])
    class A:pass
    o=A();o.out=str(d/'normalized');o.rosc=str(ROOT/'RosC_BAM35932.1.fasta');o.rosd=str(ROOT/'RosD_BAM35933.1.fasta');o.inputs=[str(user_input)]
    m.normalize(o)
    norm=m.read_fasta(d/'normalized'/'candidates_unique.faa')
    assert len(norm)==2, norm
    with (d/'normalized'/'candidate_index.tsv').open(encoding='utf-8-sig') as f:
        audit=list(csv.DictReader(f,delimiter='\t'))
    assert any(x['status']=='exact_RosD_paralog_excluded' for x in audit)
    assert any(x['status'].startswith('exact_duplicate_of:') for x in audit)
    def h(pident=50,score=200):
        return {'pident':pident,'span_coverage_pct':95,'qcovs':95,'evalue':1e-50,'bitscore':score}
    assert m.classify(h(55,200),h(30,120),a)[0]=='retain_provisional_RosC_preferred'
    assert m.classify(h(55,100),h(70,130),a)[0]=='review_RosD_preferred'
    assert m.classify(h(55,100),h(70,99),a)[0]=='review_paralog_ambiguous'
    assert m.classify(h(24,200),None,a)[0]=='exclude_numeric'
    aln=d/'aln.faa'
    m.write_fasta(aln,[(m.ROS_C_REF,rc),('a',a),('b',b),('bad_cys',c)])
    model,mapping,excluded,qc=m.process_alignment(aln,ROOT/'RosC_BAM35932.1.fasta')
    assert len(model)==3, (model,excluded)
    assert qc['model_length']==405
    assert any('C354_mismatch_or_gap' in x['reason'] for x in excluded)
    assert mapping[353]['model_column']==354
    n,w,neff=m.calc_neff(model)
    assert n==[3,3,3],n
    # Query multi-HSP strict first 10 tokens, qcovs != ppos and best score selection
    tsv=d/'blast.tsv'
    tsv.write_text('RosC_REF_BAM35932.1\tRosC_H000001\t52\t395\t1\t395\t1e-70\t300\t97\t67\n'
                   'RosC_REF_BAM35932.1\tRosC_H000001\t25\t45\t10\t55\t1e-11\t35\t98\t40\n')
    best=m.best_blast_hits(tsv)
    assert best['RosC_H000001']['qcovs']==97 and best['RosC_H000001']['ppos']==67
print('PASS: sequence invariants, normalization, RosD discrimination, anchor QC, projected dedup and Neff weighting')
