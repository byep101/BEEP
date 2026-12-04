"""Positive control against the verified fixed Pfam37 profiles before cohort analysis."""
import importlib.util
import json
import subprocess
from pathlib import Path

BASE=Path(__file__).resolve().parents[1]
spec=importlib.util.spec_from_file_location('kit',BASE/'toolkit_stage1_20261204/mpad_stage1.py')
kit=importlib.util.module_from_spec(spec);spec.loader.exec_module(kit)
RUN=BASE/'round1_stage1_01'
OUT=RUN/'reference_domain_control'
OUT.mkdir(exist_ok=True)
kit.extract_profiles(BASE/'resources/pfam37/Pfam-A.hmm.gz',OUT/'profiles.hmm')
with (OUT/'hmmsearch.log').open('w') as f:
    subprocess.run(['hmmsearch','--cut_ga','--noali','--domtblout',str(OUT/'domains.tbl'),
                    str(OUT/'profiles.hmm'),str(RUN/'reference.faa')],stdout=f,check=True)
domains=kit.domains(OUT/'domains.tbl')[kit.REF]
result=dict(architecture=kit.architecture(domains),envelopes=dict(domains),
            anchor_positions=kit.ANCHORS,
            all_anchors_inside_P450=all(domains['PF00067'][0][0]<=p<=domains['PF00067'][0][1]
                                      for p in kit.ANCHORS),
            note='HMM envelopes are predictions, not experimentally determined natural domain boundaries')
assert result['architecture']=='fusion' and result['all_anchors_inside_P450']
(OUT/'result.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
