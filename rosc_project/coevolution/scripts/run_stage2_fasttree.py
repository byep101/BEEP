"""Independent exploratory tree on the identical IQ-TREE input."""
from pathlib import Path
import datetime as dt,hashlib,json,subprocess
ROOT=Path(__file__).resolve().parents[3]
RUN=ROOT/'rosc_project/coevolution/round2_alignment_phylogeny_20261124'
KIT=ROOT/'rosc_project/coevolution/toolkit_stage2_20261118/RosC_stage2_package'
dest=RUN/'phylogeny_fasttree';dest.mkdir(exist_ok=False)
binary=RUN/'tools/FastTree'
compile_cmd=['gcc','-O3','-o',str(binary),str(KIT/'tools/FastTree.c'),'-lm']
with (dest/'compile.log').open('w') as f:subprocess.run(compile_cmd,stdout=f,stderr=subprocess.STDOUT,check=True)
cmd=[str(binary),'-lg','-gamma','-seed','20261118','-log',str(dest/'FastTree_251.log'),str(RUN/'tree_input/RosC_RosD_tree_only.faa')]
with (dest/'FastTree_251.nwk').open('w') as out,(dest/'console.log').open('w') as err:
    subprocess.run(cmd,stdout=out,stderr=err,check=True)
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
(dest/'execution.json').write_text(json.dumps(dict(completed_utc=dt.datetime.now(dt.timezone.utc).isoformat(),compile_argv=compile_cmd,
    tree_argv=cmd,binary_sha256=sha(binary),source_sha256=sha(KIT/'tools/FastTree.c'),input_sha256=sha(RUN/'tree_input/RosC_RosD_tree_only.faa'),
    status='EXPLORATORY_COMPLETE',support='SH-like local support; not bootstrap',purpose='Same-alignment algorithm sensitivity; does not replace IQ-TREE'),indent=2)+'\n')
print('Exploratory same-input tree complete')
