"""Traceable structural correspondences; local fit is not functional equivalence."""
import hashlib
import json
import re
import subprocess
from pathlib import Path
import numpy as np
import pandas as pd
from structure_utils import read_structures,minimum_distance,write_ca,pdb_residues
from compare_structures import load_scores

RUN=Path(__file__).resolve().parents[1];REPO=RUN.parents[2]
F=REPO/'mpade_mpad_project/coevolution/round1_freeze_20261204'
OUT=RUN/'results/alignment'
BIN=RUN/'tools/USalign/USalign'


def main():
    OUT.mkdir(parents=True,exist_ok=True)
    structures=read_structures(REPO,F);scores,_=load_scores()
    mpad=structures['MpaD']['residues'];source=RUN/'results/structure/MpaD_CA.pdb'
    consensus=pd.read_csv(RUN/'results/structure/MpaD_consensus12_verified.tsv',sep='\t')
    maps=[];pairs=[];summaries=[];transforms={};commands=[]
    for target in ['TamI','TxtC','RosC']:
        logfile=OUT/f'MpaD_{target}.txt';matrix=OUT/f'MpaD_{target}_matrix.txt'
        argv=[str(BIN),str(source),str(RUN/f'results/structure/{target}_CA.pdb'),'-mol','prot','-mm','0','-ter','2','-do','-m',str(matrix)]
        with logfile.open('w') as log:subprocess.run(argv,stdout=log,stderr=subprocess.STDOUT,check=True)
        commands.append(argv);text=logfile.read_text()
        aligned=re.search(r'Aligned length=\s*(\d+), RMSD=\s*([\d.]+), Seq_ID=n_identical/n_aligned=\s*([\d.]+)',text)
        assert aligned
        tm=re.findall(r'TM-score=\s*([\d.]+) \(normalized by length of Structure_(\d)',text)
        matrix_rows=[]
        for line in matrix.read_text().splitlines():
            fields=line.split()
            if len(fields)==5 and fields[0] in ['0','1','2']:
                matrix_rows.append([float(x) for x in fields[1:]])
        assert len(matrix_rows)==3
        mat=np.array(matrix_rows);t=mat[:,0];rotation=mat[:,1:]
        assert np.allclose(rotation@rotation.T,np.eye(3),atol=1e-7) and abs(np.linalg.det(rotation)-1)<1e-7
        exported_source=pdb_residues(source)
        exported_target=pdb_residues(RUN/f'results/structure/{target}_CA.pdb')
        export_rounding=max(float(np.linalg.norm(r['atoms']['CA']-exported_target[(p,'')]['atoms']['CA']))
                            for p,r in structures[target]['residues'].items())
        assert export_rounding<=np.sqrt(3)*.0005+1e-9
        correspondence={}
        for a,b,d in re.findall(r'^ CA\s+\w{3} A\s*(\d+)\s*\t CA\s+\w{3} A\s*(\d+)\s*\t\s*([\d.]+)',text,re.M):
            i,j=int(a),int(b);distance=float(d)
            computed_export=np.linalg.norm(rotation@exported_source[(i,'')]['atoms']['CA']+t-exported_target[(j,'')]['atoms']['CA'])
            assert abs(computed_export-distance)<.0006
            computed=np.linalg.norm(rotation@mpad[i]['atoms']['CA']+t-structures[target]['residues'][j]['atoms']['CA'])
            assert i not in correspondence
            correspondence[i]=dict(target_ref=j,CA_fit_A=float(computed))
            maps.append(dict(target=target,MpaD_ref=i,MpaD_aa=mpad[i]['aa'],target_ref=j,
                target_aa=structures[target]['residues'][j]['aa'],CA_fit_A=float(computed),
                local_CA_fit_le3A=int(computed<=3),MpaD_pLDDT=mpad[i]['bfactor']['CA']))
        assert correspondence
        # Conserved catalytic motif anchors independently check the numbering/structural alignment.
        anchors={}
        for i,aa in {364:'E',367:'R',449:'C'}.items():
            assert i in correspondence
            j=correspondence[i]['target_ref'];assert structures[target]['residues'][j]['aa']==aa
            anchors[str(i)]=j
        target_scores=scores[target].set_index(['ref_i','ref_j'])
        for row in consensus.itertuples():
            entry=dict(target=target,MpaD_ref_i=row.ref_i,MpaD_ref_j=row.ref_j,
                       MpaD_MIp_rank=row.MIp_rank,MpaD_DCA_rank=row.DCA_rank,
                       MpaD_min_heavy_A=row.min_heavy_A,MpaD_contact_le5A=row.contact_le5A,
                       target_ref_i=np.nan,target_ref_j=np.nan,target_min_heavy_A=np.nan,target_contact_le5A=np.nan,
                       target_MIp_rank=np.nan,target_DCA_rank=np.nan,exact_target_pair_in_consensus50=np.nan,
                       target_pair_in_score_pool=0,mapping_status='alignment_gap',CA_fit_i_A=np.nan,CA_fit_j_A=np.nan)
            if row.ref_i in correspondence and row.ref_j in correspondence:
                ci,cj=correspondence[row.ref_i],correspondence[row.ref_j];i,j=ci['target_ref'],cj['target_ref']
                distance,_,_=minimum_distance(structures[target]['residues'][i],structures[target]['residues'][j])
                close=ci['CA_fit_A']<=3 and cj['CA_fit_A']<=3
                entry.update(target_ref_i=i,target_ref_j=j,target_min_heavy_A=distance,target_contact_le5A=int(distance<=5),
                             mapping_status='both_CA_fit_le3A' if close else 'one_or_both_CA_fit_gt3A',
                             CA_fit_i_A=ci['CA_fit_A'],CA_fit_j_A=cj['CA_fit_A'])
                key=tuple(sorted((i,j)))
                if key in target_scores.index:
                    scored=target_scores.loc[key];assert isinstance(scored,pd.Series)
                    entry.update(target_pair_in_score_pool=1,target_MIp_rank=int(scored.MIp_rank),target_DCA_rank=int(scored.DCA_rank),
                                 exact_target_pair_in_consensus50=int(scored.MIp_rank<=50 and scored.DCA_rank<=50))
            pairs.append(entry)
        summaries.append(dict(target=target,target_structure=structures[target]['label'],source_window='DAA35181.1 52-501',
            source_length=450,target_observed_CA=len(structures[target]['residues']),
            aligned_length_reported=int(aligned[1]),mapped_pairs=len(correspondence),RMSD_reported_A=float(aligned[2]),
            sequence_identity_reported=float(aligned[3]),TM_score_source_normalized=float(dict((b,a) for a,b in tm)['1']),
            TM_score_target_normalized=float(dict((b,a) for a,b in tm)['2']),
            target_CA_export_rounding_max_A=export_rounding,
            anchor_364_target=anchors['364'],anchor_367_target=anchors['367'],anchor_449_target=anchors['449']))
        transforms[target]=dict(rotation=rotation.tolist(),translation=t.tolist(),anchors=anchors)
        # For a common display frame, invert the source->target transform.
        mapped={}
        for p,r in structures[target]['residues'].items():
            mapped[p]={**r,'atoms':{name:(xyz-t)@rotation for name,xyz in r['atoms'].items()}}
        write_ca(OUT/f'{target}_in_MpaD_frame_CA.pdb',mapped)
    pd.DataFrame(maps).to_csv(OUT/'all_structural_correspondences.csv',index=False)
    pd.DataFrame(pairs).to_csv(OUT/'MpaD_consensus12_cross_system.csv',index=False)
    pd.DataFrame(summaries).to_csv(OUT/'alignment_summary.csv',index=False)
    colors={'MpaD':'gray70','TamI':'cyan','TxtC':'salmon','RosC':'green'}
    lines=['# Run from this alignment directory. CA-only structural comparison.','reinitialize',
           'load ../structure/MpaD_CA.pdb, MpaD']
    for name in ['TamI','TxtC','RosC']:lines.append(f'load {name}_in_MpaD_frame_CA.pdb, {name}')
    lines+=['hide everything','show ribbon']+[f'color {c}, {name}' for name,c in colors.items()]
    lines+=['bg_color white','orient','zoom all','set ray_opaque_background, off']
    (OUT/'view_four_systems.pml').write_text('\n'.join(lines)+'\n')
    result=dict(status='PASS',USalign_binary_sha256=hashlib.sha256(BIN.read_bytes()).hexdigest(),
        USalign_archive_sha256=hashlib.sha256((RUN/'tools/USalignLinux64.zip').read_bytes()).hexdigest(),
        source='https://zhanggroup.org/US-align/bin/module/USalignLinux64.zip',
        commands=commands,transforms=transforms,CA_distance_recalculation_tolerance_A=.0006,
        export_policy='CA-only PDB inputs rounded to 0.001 A; USalign printed distances checked against these exact inputs; mapping residuals then recalculated using native coordinates',
        local_fit_descriptor='both endpoint CA residuals <=3 A is a descriptive filter, not a calibrated equivalence probability',
        scope='sequence-independent core structural alignment; does not establish orthology, equivalent function, or mutation transferability')
    (OUT/'validation.json').write_text(json.dumps(result,indent=2)+'\n')
    print(pd.DataFrame(summaries).to_string(index=False))
    df=pd.DataFrame(pairs)
    for target,group in df.groupby('target'):
        print(target,dict(mapped=int(group.target_ref_i.notna().sum()),close_fit=int((group.mapping_status=='both_CA_fit_le3A').sum()),
                          counterparts_in_consensus=int(group.exact_target_pair_in_consensus50.fillna(0).sum())))


if __name__=='__main__':main()
