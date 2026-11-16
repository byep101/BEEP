"""End-to-end wiring test with tiny MOCK BLAST/MAFFT executables (no real biology)."""
from pathlib import Path
import subprocess, tempfile, sys, os, json
from importlib.util import module_from_spec, spec_from_file_location
ROOT=Path(__file__).resolve().parents[1]
s=spec_from_file_location('m',ROOT/'rosc_stage1.py');m=module_from_spec(s);s.loader.exec_module(m)
rc=m.one_reference(ROOT/'RosC_BAM35932.1.fasta','RosC',405,m.ANCHORS)
ref=ROOT/'RosC_BAM35932.1.fasta';rd=ROOT/'RosD_BAM35933.1.fasta'
with tempfile.TemporaryDirectory() as td:
    work=Path(td);bindir=work/'bin';bindir.mkdir()
    for prog,script in {
      'makeblastdb':'#!/bin/sh\nexit 0\n',
      'blastp':'''#!/usr/bin/env python3
import sys
from pathlib import Path
args=sys.argv
q=Path(args[args.index('-query')+1]).read_text().splitlines()[0]
o=Path(args[args.index('-out')+1])
rows=[]
for i in range(1,4):
 uid=f'RosC_H{i:06d}'
 b=250 if 'RosC_REF' in q else 120
 rows.append(f'{q[1:].split()[0]}\\t{uid}\\t55\\t405\\t1\\t405\\t1e-90\\t{b}\\t100\\t60\\n')
o.write_text(''.join(rows))
''',
      'mafft':'#!/bin/sh\nfor last; do :; done\ncat "$last"\n'
    }.items():
      f=bindir/prog;f.write_text(script);f.chmod(0o755)
    raw=work/'raw.faa'
    def mutate(n):
        p=10+n
        return rc[:p-1]+('A' if rc[p-1]!='A' else 'V')+rc[p:]
    m.write_fasta(raw,[(f'candidate_{i}',mutate(i)) for i in range(1,4)])
    env={**os.environ, 'PATH':str(bindir)+':'+os.environ.get('PATH','')}
    stages=[['normalize','--rosc',str(ref),'--rosd',str(rd),'--inputs',str(raw),'--out',str(work/'02_intake')],
       ['screen','--intake',str(work/'02_intake'),'--out',str(work/'02_intake'/'screen')],
       ['msa-neff','--fasta',str(work/'02_intake'/'screen'/'rosc_provisional_plus_ref.faa'),
        '--reference',str(work/'02_intake'/'rosc_ref.faa'),'--out',str(work)]]
    for args in stages:
        subprocess.run([sys.executable,str(ROOT/'rosc_stage1.py'),*args],env=env,check=True)
    j=json.loads((work/'05_qc'/'Neff_QC_summary.json').read_text())
    assert j['N']==4 and j['L']==405 and j['Neff']>=1
    assert (work/'02_intake'/'screen'/'screen_audit.tsv').exists()
    print('PASS mock integration N/L/Neff',j['N'],j['L'],j['Neff'])
