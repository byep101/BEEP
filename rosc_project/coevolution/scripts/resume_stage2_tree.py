"""Resume the unchanged IQ-TREE command using its saved ModelFinder cache."""
from pathlib import Path
import datetime as dt,hashlib,json,shutil,subprocess
ROOT=Path(__file__).resolve().parents[3]
RUN=ROOT/'rosc_project/coevolution/round2_alignment_phylogeny_20261124'
OUT=RUN/'phylogeny'
stamp=lambda:dt.datetime.now(dt.timezone.utc).isoformat()
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
record=json.loads((OUT/'execution.json').read_text())
assert subprocess.run(['pgrep','-x','iqtree2'],stdout=subprocess.DEVNULL).returncode==1,'IQ-TREE process already active'
assert not (OUT/'RosC_RosD_IQTREE.treefile').exists(),'Inspect completed output instead of resuming'
assert sha(RUN/'tree_input/RosC_RosD_tree_only.faa')==record['input_sha256']
assert sha(record['tool']['binary'])==record['tool']['binary_sha256']
assert not (OUT/'execution_interrupted_20261124.json').exists(),'This resume already started'
old=dict(record,status='INTERRUPTED_NO_ACTIVE_PROCESS',observed_utc=stamp(),exit_code_not_observed=True)
(OUT/'execution_interrupted_20261124.json').write_text(json.dumps(old,indent=2)+'\n')
for suffix in ['log','model.gz']:
    p=OUT/('RosC_RosD_IQTREE.'+suffix)
    if p.exists():shutil.copy2(p,OUT/('attempt1_snapshot.'+suffix))
record.update(status='RESUMED_RUNNING',resumed_utc=stamp(),resume_argv=record['argv'],
              resume_input_model_cache_sha256=sha(OUT/'RosC_RosD_IQTREE.model.gz'),
              note='Original command and inputs unchanged; model cache reused; initial attempt logs preserved')
def save():(OUT/'execution.json').write_text(json.dumps(record,indent=2)+'\n')
save()
with (OUT/'resume_console.log').open('x') as f:
    result=subprocess.run(record['argv'],stdout=f,stderr=subprocess.STDOUT)
record.update(finished_utc=stamp(),returncode=result.returncode,status='COMPLETE_PENDING_QC' if result.returncode==0 else 'FAILED')
save()
print(json.dumps(record,indent=2))
raise SystemExit(result.returncode)
