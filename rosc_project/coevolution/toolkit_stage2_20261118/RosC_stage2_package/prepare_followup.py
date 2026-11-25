#!/usr/bin/env python3
"""Make unaligned inputs and an explicit, tree-only column mask."""
import argparse,csv,json
from pathlib import Path
from alignment_review import read_fasta,AA
REF='RosC_REF_BAM35932.1'
def fasta_out(p,d): Path(p).write_text(''.join('>'+i+'\n'+s+'\n' for i,s in d.items()))
def main():
    ap=argparse.ArgumentParser();sub=ap.add_subparsers(dest='command',required=True)
    p=sub.add_parser('inputs');p.add_argument('--source-root',required=True);p.add_argument('--out',required=True)
    p=sub.add_parser('tree-mask');p.add_argument('--msa',required=True);p.add_argument('--out',required=True)
    args=ap.parse_args();out=Path(args.out);out.mkdir(parents=True,exist_ok=False)
    if args.command=='inputs':
        b=Path(args.source_root)/'rosc_project/coevolution/round1_homolog_neff_20261116'
        rows=read_fasta(b/'03_msa/RosC_full_MSA.faa');rows={i:s.replace('-','') for i,s in rows.items()}
        assert len(rows)==250 and len(rows[REF])==405
        fasta_out(out/'same250.faa',rows)
        rosD=read_fasta(b/'00_reference/RosD_reference.faa');assert len(rosD)==1
        for rid,seq in rosD.items():
            assert rid not in rows;rows[rid]=seq
        fasta_out(out/'with_RosD_251.faa',rows)
        fasta_out(out/'RosD_control.faa',rosD)
    else:
        rows=read_fasta(args.msa);assert REF in rows
        assert any(i.startswith('RosD') for i in rows), 'Missing RosD control'
        cols=[];meta=[];p=0
        for col,c in enumerate(rows[REF]):
            if c=='-':continue
            p+=1;occ=sum(s[col] in AA for s in rows.values())/len(rows)
            if occ>=.7:cols.append(col)
            meta.append([p,col+1,occ,occ>=.7])
        if len(cols)<100:raise ValueError('Too few tree columns')
        fasta_out(out/'RosC_RosD_tree_only.faa',{i:''.join(s[c] for c in cols) for i,s in rows.items()})
        with (out/'tree_column_mask.tsv').open('w') as f:
            w=csv.writer(f,delimiter='\t');w.writerow(['reference_position','msa_column','occupancy','retained_tree_only']);w.writerows(meta)
        (out/'scope.json').write_text(json.dumps({'N':len(rows),'L':len(cols),'purpose':'tree only; not coevolution MSA','RosD_in_coevolution_model':False},indent=2)+'\n')
if __name__=='__main__':main()
