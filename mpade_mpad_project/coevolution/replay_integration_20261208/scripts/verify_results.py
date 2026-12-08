"""Read-only scientific checks plus deterministic validation record; standard library."""
import csv
import hashlib
import json
import math
import re
from pathlib import Path

RUN=Path(__file__).resolve().parents[1];REPO=RUN.parents[2]
F=REPO/'mpade_mpad_project/coevolution/round1_freeze_20261204'


def rows(path,sep=','):
    with path.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f,delimiter=sep))


def sums(root,path):
    count=0
    for line in path.read_text(encoding='utf-8-sig').splitlines():
        expected,name=line.split(maxsplit=1);name=name.lstrip('*')
        p=(root/name).resolve();assert hashlib.sha256(p.read_bytes()).hexdigest()==expected,str(p);count+=1
    return count


def main():
    verified={}
    verified['replay_source_hashes']=sums(RUN/'input/mpad_replay',RUN/'input/mpad_replay/SHA256SUMS')
    verified['result_archive_source_hashes']=sums(RUN/'input/round1_frozen',RUN/'input/round1_frozen/SHA256SUMS')
    verified['frozen_directory_hashes']=sums(F,F/'SHA256SUMS')
    default=F.parent/'round1_refseq_completed_20261204/analysis'
    verified['default_analysis_hashes']=sums(default,default/'SHA256SUMS')
    frozen=json.loads((RUN/'results/audit/frozen_validation.json').read_text());assert frozen['status']=='PASS'
    for name,expected in {'refseq_default':(8,445,3.),'reviewed_union':(14,446,5.285714285714286),'fungal_p450_background':(480,437,191.99290283012127)}.items():
        r=frozen['cohorts'][name];assert (r['N'],r['L'])==expected[:2] and math.isclose(r['Neff'],expected[2],abs_tol=1e-12)
    assert frozen['independently_recomputed_MI_pairs']==95266 and frozen['frozen_eligible_pairs']==88080
    assert frozen['frozen_replay_global_max_abs_MIp']==0 and abs(frozen['frozen_replay_global_max_abs_CN']-5.2e-5)<1e-12
    # Independent standard-library coordinate calculation, without importing structure_utils.
    atoms={}
    for line in (F/'background_structure/I7LRH3.pdb').read_text().splitlines():
        if not line.startswith('ATOM  ') or line[21]!='A' or line[76:78].strip() in {'H','D'}:continue
        occ=float(line[54:60])
        if occ<=0:continue
        p=int(line[22:26]);name=line[12:16].strip();priority=(-occ,line[16].strip())
        key=(p,name);xyz=tuple(float(line[a:b]) for a,b in [(30,38),(38,46),(46,54)])
        if key not in atoms or priority<atoms[key][0]:atoms[key]=(priority,xyz)
    by_res={}
    for (p,_),(_,xyz) in atoms.items():by_res.setdefault(p,[]).append(xyz)
    consensus=rows(RUN/'results/structure/MpaD_consensus12_verified.tsv','\t')
    assert len(consensus)==12
    contact=0
    for row in consensus:
        i,j=int(row['ref_i']),int(row['ref_j'])
        distance=min(math.dist(a,b) for a in by_res[i] for b in by_res[j])
        assert abs(distance-float(row['min_heavy_A']))<1e-10
        assert int(distance<=5)==int(row['contact_le5A']);contact+=int(distance<=5)
    assert contact==7;verified['independent_consensus_distances']=12
    table=rows(RUN/'results/four_system_summary.csv')
    expected={'TamI':(4,10,21),'TxtC':(3,12,23),'RosC':(7,16,32),'MpaD':(5,12,29)}
    for row in table:assert tuple(int(row[f'Top{k}_intersection']) for k in [20,50,100])==expected[row['system']]
    common=rows(RUN/'results/structure/four_system_consensus_top50.csv');assert len(common)==50
    cross=rows(RUN/'results/alignment/MpaD_consensus12_cross_system.csv');assert len(cross)==36
    maps=rows(RUN/'results/alignment/all_structural_correspondences.csv')
    for target in ['TamI','TxtC','RosC']:
        selected=[r for r in maps if r['target']==target]
        assert len({r['MpaD_ref'] for r in selected})==len({r['target_ref'] for r in selected})==len(selected)
        anchors={int(r['MpaD_ref']):r for r in selected if int(r['MpaD_ref']) in {364,367,449}}
        assert {p:r['target_aa'] for p,r in anchors.items()}=={364:'E',367:'R',449:'C'}
    for md in [RUN/'README.md',RUN.parent/'README.md']:
        for link in re.findall(r'\[[^\]]*\]\(([^)\s]+)\)',md.read_text(encoding='utf-8')):
            if link.startswith(('https://','http://','#')):continue
            assert (md.parent/link).exists(),(str(md),link)
    for name in ['four_system_comparison','MpaD_consensus12','P450_structural_overlays']:
        assert (RUN/f'results/figures/{name}.png').stat().st_size>10000
        assert (RUN/f'results/figures/{name}.svg').stat().st_size>10000
    for path in (RUN/'scripts').glob('*.py'):compile(path.read_text(encoding='utf-8'),str(path),'exec')
    manifest=RUN/'SHA256SUMS'
    if manifest.exists():sums(RUN,manifest)
    result=dict(status='PASS',checks=verified,four_system_consensus_rows=50,cross_system_mapping_rows=36,
        scientific_scope='exploratory broad fungal P450 core; no MpaD functional-specific or fusion-interface conclusion',
        DCA_convergence_confirmed=False)
    (RUN/'results/verification.json').write_text(json.dumps(result,indent=2)+'\n')
    completion=json.loads((RUN/'results/completion.json').read_text());completion['status']='COMPLETE_VALIDATED'
    (RUN/'results/completion.json').write_text(json.dumps(completion,indent=2)+'\n')
    print(json.dumps(result,indent=2))


if __name__=='__main__':main()
