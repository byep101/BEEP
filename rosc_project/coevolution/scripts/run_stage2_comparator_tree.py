"""Exploratory TylI control subrun; never alters the 251-sequence formal tree."""
from pathlib import Path
import datetime as dt,hashlib,json,subprocess,sys
from Bio import Phylo,SeqIO
from analyze_stage2_tree import branches
ROOT=Path(__file__).resolve().parents[3]
RUN=ROOT/'rosc_project/coevolution/round2_alignment_phylogeny_20261124'
OUT=RUN/'functional_comparator/TylI_comparator_20261125'
KIT=ROOT/'rosc_project/coevolution/toolkit_stage2_20261118/RosC_stage2_package'
OUT.mkdir(exist_ok=False)
raw={r.id:str(r.seq) for r in SeqIO.parse(RUN/'inputs/with_RosD_251.faa','fasta')}
tyl=SeqIO.read(RUN/'functional_comparator/TylI_AAA21341.1.genpept','genbank')
raw['TylI_REF_AAA21341.1']=str(tyl.seq)
(OUT/'input252.faa').write_text(''.join('>'+i+'\n'+s+'\n' for i,s in raw.items()))
commands=[]
def execute(cmd,stdout,stderr):
    commands.append(cmd)
    with Path(stdout).open('w') as out,Path(stderr).open('w') as err:subprocess.run(cmd,stdout=out,stderr=err,check=True)
execute(['mafft','--localpair','--maxiterate','1000','--thread','2',str(OUT/'input252.faa')],OUT/'LINSI252.faa',OUT/'mafft.log')
aligned={r.id:str(r.seq) for r in SeqIO.parse(OUT/'LINSI252.faa','fasta')}
assert set(raw)==set(aligned) and all(aligned[i].replace('-','')==s for i,s in raw.items())
cmd=[sys.executable,str(KIT/'prepare_followup.py'),'tree-mask','--msa',str(OUT/'LINSI252.faa'),'--out',str(OUT/'tree_input')]
commands.append(cmd);subprocess.run(cmd,check=True)
execute([str(RUN/'tools/FastTree'),'-lg','-gamma','-seed','20261125','-log',str(OUT/'fasttree.log'),str(OUT/'tree_input/RosC_RosD_tree_only.faa')],OUT/'tree252.nwk',OUT/'fasttree_console.log')
tree=Phylo.read(OUT/'tree252.nwk','newick');assert {t.name for t in tree.get_terminals()}==set(raw)
ref='RosC_REF_BAM35932.1';rosD=next(i for i in raw if i.startswith('RosD'));tylid='TylI_REF_AAA21341.1'
clades=[]
for left,right,label,length in branches(tree).values():
    side=left if ref in left else right
    if rosD not in side and tylid in side:clades.append(dict(size=len(side),SH_like_support=label,members=sorted(side)))
clades.sort(key=lambda r:r['size'])
summary=dict(subrun_id='TylI_comparator_20261125',status='EXPLORATORY_COMPLETE',N=252,
             L=json.loads((OUT/'tree_input/scope.json').read_text())['L'],input_sequences_preserved=True,
             primary_251_tree_changed=False,MIp_DCA_run=False,
             smallest_unrooted_split_containing_RosC_and_TylI_excluding_RosD=clades[0] if clades else None,
             nearest_TylI=[dict(sequence_id=t.name,distance=tree.distance(tylid,t)) for t in sorted((t for t in tree.get_terminals() if t.name!=tylid),key=lambda t:tree.distance(tylid,t))[:5]],
             support_note='FastTree SH-like support; no bootstrap; no functional assignments',commands=commands,
             completed_utc=dt.datetime.now(dt.timezone.utc).isoformat(),input_sha256=hashlib.sha256((OUT/'input252.faa').read_bytes()).hexdigest())
(OUT/'summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
