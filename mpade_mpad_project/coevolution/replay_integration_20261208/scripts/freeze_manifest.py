"""Freeze reviewable deliverables; Git object cache and duplicate exports are scratch."""
import hashlib,json
from pathlib import Path
RUN=Path(__file__).resolve().parents[1]
assert json.loads((RUN/'results/verification.json').read_text())['status']=='PASS'
assert json.loads((RUN/'results/completion.json').read_text())['status']=='COMPLETE_VALIDATED'
skip_dirs={'input/frozen_objects','input/frozen_commit','input/refseq_completed'}
skip_files={'input/frozen_commit.zip','input/refseq_completed.zip','tools/USalign/USalign'}
selected=[]
for p in RUN.rglob('*'):
    if not p.is_file():continue
    relative=p.relative_to(RUN).as_posix()
    if '__pycache__' in p.parts or relative=='SHA256SUMS' or relative in skip_files:continue
    if any(relative.startswith(prefix+'/') for prefix in skip_dirs):continue
    selected.append((relative,hashlib.sha256(p.read_bytes()).hexdigest()))
(RUN/'SHA256SUMS').write_text(''.join(f'{h}  {name}\n' for name,h in sorted(selected)))
print('Frozen deliverable hashes:',len(selected))
