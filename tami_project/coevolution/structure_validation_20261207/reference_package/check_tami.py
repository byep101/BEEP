"""Rebuild the TamI structure tables from the BEEP frozen inputs. Python 3.8+."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
from typing import NamedTuple

SITE_POSITIONS = (101, 244, 295)
AA = dict(zip("ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL".split(), "ARNDCQEGHILKMFPSTWYV"))


class Atom(NamedTuple):
    name: str
    element: str
    xyz: tuple
    resname: str
    occupancy: float
    alt: str
    serial: int


def rows(path, delim=","):
    with path.open(encoding="utf-8-sig", newline="") as f:
        yield from csv.DictReader(f, delimiter=delim)


def write_csv(path, records):
    with path.open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(records[0]))
        w.writeheader()
        w.writerows(records)


def atoms_from_pdb(path):
    groups = {}
    for line in path.read_text().splitlines():
        if line[:6].strip() not in {"ATOM", "HETATM"} or line[21] != "A" or line[26] != " ":
            continue
        resname, pos = line[17:20].strip(), int(line[22:26])
        element, name = line[76:78].strip(), line[12:16].strip()
        if resname not in {*AA, "V0A", "HEM"} or element in {"H", "D"}:
            continue
        atom = Atom(name, element, tuple(float(line[i:i+8]) for i in (30,38,46)),
                    resname, float(line[54:60]), line[16], int(line[6:11]))
        options = groups.setdefault(pos, {})
        prev = options.get(name)
        if prev is None or (-atom.occupancy, atom.alt) < (-prev.occupancy, prev.alt):
            options[name] = atom
    return groups


def closest(group1, group2):
    return min((math.dist(a.xyz, b.xyz), a.name, b.name) for a in group1.values() for b in group2.values())


def pairkey(r):
    return int(r["reference_i"]), int(r["reference_j"])


def analyse(repo, out):
    tami = repo / "tami_project"
    root = tami / "coevolution/round2/TamI_round2_supplemental_search_v1"
    scores = root / "07_coevolution"
    mpath = scores / "MIp_pairs.csv"
    dpath = scores / "dca/DCA_pairs.csv"
    cmap = root / "06_final_msa/prepare/column_map.tsv"
    pdb = tami / "data/raw/pdb/6XA2_TamI_tirandamycinC_bound.pdb"
    for path, metadata in [(mpath,scores/"mi_summary.json"), (dpath,scores/"dca/dca_summary.json")]:
        assert hashlib.sha256(path.read_bytes().replace(b"\r\n",b"\n").replace(b"\n",b"\r\n")).hexdigest() == json.loads(metadata.read_text(encoding="utf-8-sig"))["pairs_sha256"], path
    col = {int(r["reference_position"]):r for r in rows(cmap,"\t")}
    atoms = atoms_from_pdb(pdb)
    for p, group in atoms.items():
        if 2 <= p <= 413:
            assert AA[group["CA"].resname] == col[p]["reference_aa"], p

    eligible = {pairkey(r):float(r["mip"]) for r in rows(mpath) if r["eligible_nonlocal_variable"]=="1"}
    dca = {pairkey(r):float(r["cn"]) for r in rows(dpath) if pairkey(r) in eligible}
    assert len(eligible)==75137 and eligible.keys()==dca.keys()
    top = []
    for values,top20 in [(eligible,"MIp_top20_pairs.csv"), (dca,"DCA_CN_top20_pairs.csv")]:
        keys = sorted(values,key=lambda k:(-values[k], *k))[:50]
        assert keys[:20]==[pairkey(r) for r in rows(scores/top20)]
        top.append({k:n for n,k in enumerate(keys,1)})
    common = [k for k in top[0] if k in top[1]]
    assert len(common)==10
    ligand, iron = atoms[502], {"FE":atoms[501]["FE"]}
    assert list(ligand.values())[0].resname=="V0A"
    checks = {int(r["reference_position"]):r for r in rows(scores/"benchmark_summary.csv")}
    # Frozen residue ranks give tied scores their shared competition rank.
    for scores_by_pair, field in [(eligible, "MIp_rank"), (dca, "DCA_CN_rank")]:
        maxima = {}
        for pair, score in scores_by_pair.items():
            for pos in pair:
                maxima[pos] = max(score, maxima.get(pos, -math.inf))
        for pos in SITE_POSITIONS:
            rank = 1 + sum(value > maxima[pos] for value in maxima.values())
            assert rank == int(checks[pos][field]), (pos, field, rank)
    out.mkdir(parents=True,exist_ok=True)
    pairs = []
    for idx,(i,j) in enumerate(common,1):
        x,y = (col[n]["reference_aa"]+str(n) for n in (i,j))
        d,ai,aj = closest(atoms[i],atoms[j])
        dl = min(closest(atoms[n],ligand)[0] for n in (i,j))
        pairs.append(dict(id=idx,pair=x+"-"+y,i=i,j=j,model_i=col[i]["model_column"],model_j=col[j]["model_column"],
                          MIp_rank=top[0][i,j],DCA_CN_rank=top[1][i,j],MIp=eligible[i,j],DCA_CN=dca[i,j],
                          min_heavy_A=round(d,6),atom_i=ai,atom_j=aj,within_5A=int(d<=5),
                          closest_endpoint_to_substrate_A=round(dl,6)))
    sites = []
    for p in SITE_POSITIONS:
        assert AA[atoms[p]["CA"].resname]==col[p]["reference_aa"]=="L"
        d,a,b = closest(atoms[p],ligand)
        h,c,_ = closest(atoms[p],iron)
        sites.append(dict(site="L"+str(p),reference=p,model_col=col[p]["model_column"],chain="A",PDB_author=p,
                          MIp_rank=checks[p]["MIp_rank"],DCA_CN_rank=checks[p]["DCA_CN_rank"],
                          to_substrate_A=round(d,6),site_atom=a,substrate_atom=b,to_heme_Fe_A=round(h,6),site_atom_for_Fe=c))
    write_csv(out/"consensus_pairs.csv",pairs)
    write_csv(out/"pocket_sites.csv",sites)
    return pairs,sites,atoms,pdb


if __name__=="__main__":
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument("repo",type=Path,help="BEEP repository root")
    a.add_argument("output",type=Path,help="Directory for two output CSVs")
    args=a.parse_args()
    pairs,sites,_,_=analyse(args.repo,args.output)
    print(f"{len(pairs)} shared pairs, {sum(r['within_5A'] for r in pairs)} contacts at 5 angstroms, {len(sites)} literature sites.")
