#!/usr/bin/env python3
"""Compare reference-indexed residue correspondence, never change the old MSA."""
import argparse,csv,json
from pathlib import Path

AA=set('ACDEFGHIKLMNPQRSTVWY')
def read_fasta(path):
    d={}; rid=None
    for line in Path(path).read_text(encoding='utf-8-sig').splitlines():
        if line.startswith('>'):
            rid=line[1:].split()[0]
            if rid in d: raise ValueError('Duplicate ID '+rid)
            d[rid]=''
        elif line.strip(): d[rid]+=line.strip().upper().replace('.','-')
    if len(set(map(len,d.values())))!=1: raise ValueError('Non-rectangular alignment')
    return d
def correspondence(msa,refid):
    cols=[i for i,c in enumerate(msa[refid]) if c!='-']; out={}
    for rid,seq in msa.items():
        raw=[]; k=0
        for c in seq:
            if c!='-': k+=1; raw.append(k)
            else: raw.append(None)
        out[rid]=[(seq[c],raw[c]) for c in cols]
    return out
def compare(old,new,refid,out):
    if set(old)!=set(new): raise ValueError('IDs differ; compare the same 250 sequences')
    if any(old[k].replace('-','')!=new[k].replace('-','') for k in old):
        raise ValueError('Ungapped sequence changed')
    a=correspondence(old,refid); b=correspondence(new,refid)
    L=len(a[refid]); n=len(a); summary=[]; details=[]
    for p in range(L):
        both=stable=oldn=newn=0
        for rid in a:
            aa,ai=a[rid][p]; ba,bi=b[rid][p]
            oldn+=aa in AA; newn+=ba in AA
            if aa in AA and ba in AA: both+=1; stable+=ai==bi
            if 159<=p<195:
                details.append([rid,p+1,aa,ai,ba,bi,'same_raw_residue' if ai is not None and ai==bi else 'both_gap' if ai is None and bi is None else 'changed_mapping'])
        summary.append([p+1,oldn/n,newn/n,both,stable,stable/both if both else ''])
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    for name,rows,header in [('alignment_site_stability.tsv',summary,['reference_position','baseline_occupancy','alternative_occupancy','both_observed','same_raw_residue','same_raw_residue_fraction']),('FG_loop_sequence_correspondence.tsv',details,['sequence_id','reference_position','baseline_aa','baseline_raw_index','alternative_aa','alternative_raw_index','status'])]:
        with (out/name).open('w') as f:
            w=csv.writer(f,delimiter='\t');w.writerow(header);w.writerows(rows)
    (out/'status.json').write_text(json.dumps({'N':n,'L_reference':L,'input_sequences_preserved':True,'automatic_model_replacement':False,'interpretation':'alignment sensitivity only; stable mapping does not prove orthology'},indent=2)+'\n')
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--baseline',required=True);ap.add_argument('--alternative',required=True);ap.add_argument('--reference-id',default='RosC_REF_BAM35932.1');ap.add_argument('--out',required=True);args=ap.parse_args()
    compare(read_fasta(args.baseline),read_fasta(args.alternative),args.reference_id,args.out)
if __name__=='__main__':main()
