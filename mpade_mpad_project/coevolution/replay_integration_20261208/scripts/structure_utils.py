"""Coordinate readers with explicit model/occupancy/altloc and reference mapping."""
from pathlib import Path
import numpy as np
import pandas as pd
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.Data.PDBData import protein_letters_3to1_extended

AA3=protein_letters_3to1_extended


def select_atoms(rows):
    chosen={}
    for key,aa,name,xyz,occupancy,altloc,bfactor in rows:
        if occupancy<=0:continue
        atomkey=key+(name,)
        priority=(-occupancy,altloc)
        if atomkey not in chosen or priority<chosen[atomkey][0]:
            chosen[atomkey]=(priority,aa,name,np.asarray(xyz,dtype=float),bfactor)
    residues={}
    for key,(_,aa,name,xyz,bfactor) in chosen.items():
        reskey=key[:-1]
        r=residues.setdefault(reskey,dict(aa=aa,atoms={},bfactor={}))
        assert r['aa']==aa
        r['atoms'][name]=xyz;r['bfactor'][name]=bfactor
    return residues


def pdb_residues(path):
    rows=[];model=1
    for line in Path(path).read_text().splitlines():
        if line.startswith('MODEL '):model=int(line[10:14])
        if model!=1 or not line.startswith('ATOM  ') or line[21]!='A':continue
        element=line[76:78].strip()
        if element in {'H','D'}:continue
        aa=AA3.get(line[17:20].strip());assert aa is not None
        rows.append(((int(line[22:26]),line[26].strip()),aa,line[12:16].strip(),
                     [float(line[i:j]) for i,j in [(30,38),(38,46),(46,54)]],
                     float(line[54:60]),line[16].strip(),float(line[60:66])))
    return select_atoms(rows)


def cif_residues(path):
    d=MMCIF2Dict(str(path));rows=[]
    for i,group in enumerate(d['_atom_site.group_PDB']):
        if group!='ATOM' or d['_atom_site.auth_asym_id'][i]!='A':continue
        if int(d['_atom_site.pdbx_PDB_model_num'][i])!=1:continue
        if d['_atom_site.type_symbol'][i] in {'H','D'}:continue
        icode=d['_atom_site.pdbx_PDB_ins_code'][i];icode='' if icode in {'.','?'} else icode
        alt=d['_atom_site.label_alt_id'][i];alt='' if alt in {'.','?'} else alt
        aa=AA3.get(d['_atom_site.label_comp_id'][i]);assert aa is not None
        rows.append(((int(d['_atom_site.auth_seq_id'][i]),icode),aa,d['_atom_site.label_atom_id'][i],
                     [float(d['_atom_site.Cartn_'+axis][i]) for axis in 'xyz'],
                     float(d['_atom_site.occupancy'][i]),alt,float(d['_atom_site.B_iso_or_equiv'][i])))
    return select_atoms(rows)


def read_structures(repo,frozen):
    definitions={
        'TamI':(repo/'tami_project/data/raw/pdb/6XA2.cif',
                repo/'tami_project/coevolution/structure_validation_20261207/results/structure/6XA2_A_residue_mapping.csv',
                'reference','author_number','aa','6XA2 A'),
        'TxtC':(repo/'txtc_project/data/raw/pdb/6F0B.cif',
                repo/'txtc_project/coevolution/round1_expanded_20261110/10_official_method/results/structure/6F0B_MIp_pdb_mapping.csv',
                'ref_position','pdb_author_resid','reference_aa','6F0B A'),
        'RosC':(repo/'rosc_project/data/raw/pdb/9VGM.cif',
                repo/'rosc_project/coevolution/round1_scoring_freeze_20261127/results/structure/9VGM_A_reference_mapping.csv',
                'ref_position','author_number','ref_aa','9VGM A')}
    result={}
    for system,(path,mapfile,refcol,authorcol,aacol,label) in definitions.items():
        residues=cif_residues(path);mapping=pd.read_csv(mapfile).fillna('');mapped={}
        for row in mapping.to_dict('records'):
            if row[authorcol]=='':continue
            icode=str(row.get('insertion_code',''))
            key=(int(float(row[authorcol])),icode)
            if key not in residues:continue
            r=residues[key];assert r['aa']==row[aacol],(system,key,r['aa'],row[aacol])
            mapped[int(row[refcol])]={**r,'author_resid':key[0],'insertion_code':icode}
        result[system]=dict(label=label,path=path,mapping_file=mapfile,residues=mapped,structure_type='experimental')
    path=frozen/'background_structure/I7LRH3.pdb';residues=pdb_residues(path)
    assert sorted(key[0] for key in residues)==list(range(1,854))
    result['MpaD']=dict(label='AF-I7LRH3-F1 v6 A',path=path,
                        residues={key[0]:{**r,'author_resid':key[0],'insertion_code':key[1]} for key,r in residues.items()},
                        structure_type='predicted')
    return result


def minimum_distance(left,right):
    a=np.array(list(left['atoms'].values()));b=np.array(list(right['atoms'].values()))
    squared=((a[:,None,:]-b[None,:,:])**2).sum(axis=2)
    i,j=np.unravel_index(squared.argmin(),squared.shape)
    return float(np.sqrt(squared[i,j])),list(left['atoms'])[i],list(right['atoms'])[j]


def write_ca(path,residues,first=1,last=9999):
    selected=[(p,r) for p,r in sorted(residues.items()) if first<=p<=last and 'CA' in r['atoms']]
    reverse={aa:three for three,aa in AA3.items() if len(three)==3 and three in {'ALA','ARG','ASN','ASP','CYS','GLU','GLN','GLY','HIS','ILE','LEU','LYS','MET','PHE','PRO','SER','THR','TRP','TYR','VAL'}}
    with Path(path).open('w') as f:
        for n,(p,r) in enumerate(selected,1):
            x,y,z=r['atoms']['CA'];bf=r['bfactor']['CA']
            f.write(f'ATOM  {n:5d}  CA  {reverse[r["aa"]]:3s} A{p:4d}    {x:8.3f}{y:8.3f}{z:8.3f}{1.:6.2f}{bf:6.2f}           C\n')
        f.write('TER\nEND\n')
    return selected
