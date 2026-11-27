"""Read plmc binary header for a diagnostic, without changing model files."""
import json
import struct
from pathlib import Path
import numpy as np
from Bio import SeqIO

root=Path(__file__).resolve().parents[1]
with (root/'results/dca/plmc.params').open('rb') as f:
    dim=struct.unpack('<5i',f.read(20));params=struct.unpack('<5f',f.read(20));L,q,N,invalid,niter=dim
    abc=f.read(q).decode();w=np.fromfile(f,dtype='<f4',count=N+invalid)
    target=f.read(L).decode();offset=np.fromfile(f,dtype='<i4',count=L)
expected=np.loadtxt(root/'input/weights.txt');ref=str(next(SeqIO.parse(root/'input/focus.faa','fasta')).seq)
print(json.dumps(dict(dimensions=dim,parameters=params,alphabet=abc,weight_max_diff=float(abs(w-expected).max()),
    target_matches=target==ref,target_start=target[:30],reference_start=ref[:30],offsets=offset.tolist()),indent=2))
