"""Run the planned supported IQ-TREE with complete execution provenance."""
from pathlib import Path
import datetime as dt,hashlib,json,subprocess
ROOT=Path(__file__).resolve().parents[3]
RUN=ROOT/'rosc_project/coevolution/round2_alignment_phylogeny_20261124'
tool=json.loads((RUN/'provenance/iqtree_tool.json').read_text())
assert json.loads((RUN/'execution_status.json').read_text())['status']=='ALIGNMENT_COMPLETE_TREE_PENDING'
out=RUN/'phylogeny'
out.mkdir(exist_ok=False)
msa=RUN/'tree_input/RosC_RosD_tree_only.faa'
cmd=[tool['binary'],'-s',str(msa),'-m','MFP','-B','1000','-alrt','1000','-T','AUTO','-ntmax','4','-seed','20261118','-pre',str(out/'RosC_RosD_IQTREE')]
stamp=lambda:dt.datetime.now(dt.timezone.utc).isoformat()
record=dict(started_utc=stamp(),status='RUNNING',argv=cmd,input_sha256=hashlib.sha256(msa.read_bytes()).hexdigest(),tool=tool,
            root_interpretation='Unrooted inference; RosD is a comparator, not a validated outgroup', MIp_DCA_run=False)
def save(): (out/'execution.json').write_text(json.dumps(record,indent=2)+'\n')
save()
with (out/'console.log').open('x') as f:
    result=subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT)
record.update(finished_utc=stamp(),returncode=result.returncode,status='COMPLETE_PENDING_QC' if result.returncode==0 else 'FAILED')
save()
print(json.dumps(record,indent=2))
raise SystemExit(result.returncode)
