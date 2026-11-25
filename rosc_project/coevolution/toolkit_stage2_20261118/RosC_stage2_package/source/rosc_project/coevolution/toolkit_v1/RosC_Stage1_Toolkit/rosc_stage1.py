#!/usr/bin/env python3
"""RosC stage-1 homolog intake, RosD paralog screening and Neff-only analysis.

All output is new-only.  Biological labels are PROVISIONAL and require
phylogenetic/BGC review before any functional conclusions or DCA.
Python 3.10+, standard library; external BLAST+ and MAFFT only when invoked.
"""
from __future__ import annotations

import argparse
import csv
import datetime
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
from collections import Counter
from pathlib import Path

AA20 = set("ACDEFGHIKLMNPQRSTVWY")
BLAST_FIELDS = "qseqid sseqid pident length qstart qend evalue bitscore qcovs ppos"
BLAST_COLS = BLAST_FIELDS.split()
ANCHORS = {283: "E", 286: "R", 354: "C"}
BENCHMARKS = {107: "P", 176: "L", 248: "S", 254: "S", 277: "V", 319: "I"}
ROS_C_REF = "RosC_REF_BAM35932.1"
ROS_D_REF = "RosD_REF_BAM35933.1"


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        while True:
            part = f.read(1024 * 1024)
            if not part:
                break
            h.update(part)
    return h.hexdigest()


def get_time():
    return datetime.datetime.now(datetime.timezone.utc).isoformat()


def read_fasta(path, aligned=False):
    path = Path(path)
    records = []
    header, chunks = None, []
    with path.open("r", encoding="utf-8-sig") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(chunks).upper()))
                header = line[1:]
                chunks = []
            else:
                if header is None:
                    raise ValueError(f"FASTA missing header: {path}")
                chunks.append("".join(line.split()))
    if header is not None:
        records.append((header, "".join(chunks).upper()))
    if not records:
        raise ValueError(f"Empty FASTA: {path}")
    allowed = AA20 | set("XBZJUO*") | ({"-", "."} if aligned else set())
    for header, seq in records:
        if not seq:
            raise ValueError(f"Empty sequence: {header}")
        bad = set(seq) - allowed
        if bad:
            raise ValueError(f"Invalid residues {bad} for {header}")
    return records


def one_reference(path, label, expected_length, anchors=None):
    r = read_fasta(path)
    if len(r) != 1:
        raise ValueError(f"{label} FASTA requires 1 sequence, found {len(r)}")
    seq = r[0][1]
    if len(seq) != expected_length:
        raise ValueError(f"{label} length {len(seq)} != {expected_length}")
    if anchors:
        for pos, aa in anchors.items():
            if seq[pos - 1] != aa:
                raise ValueError(f"{label} reference at {pos}: {seq[pos-1]} != {aa}")
    return seq


def write_fasta(path, rows):
    with Path(path).open("w", encoding="utf-8", newline="\n") as f:
        for rid, seq in rows:
            f.write(f">{rid}\n")
            for i in range(0, len(seq), 80):
                f.write(seq[i:i + 80] + "\n")


def write_tsv(path, data, fields):
    with Path(path).open("w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for row in data:
            w.writerow({k: row.get(k, "") for k in fields})


def json_save(path, item):
    with Path(path).open("w", encoding="utf-8") as f:
        json.dump(item, f, ensure_ascii=False, indent=2)
        f.write("\n")


def fresh_out(path):
    p = Path(path)
    if p.exists():
        raise FileExistsError(f"Output already exists; choose a fresh path: {p}")
    p.mkdir(parents=True)
    return p


def id_of(h):
    return h.split()[0]


def normalize(args):
    out = fresh_out(args.out)
    rc = one_reference(args.rosc, "RosC", 405, {**ANCHORS, 107: "P", 176: "L"})
    rd = one_reference(args.rosd, "RosD", 403)
    write_fasta(out / "rosc_ref.faa", [(ROS_C_REF, rc)])
    write_fasta(out / "rosd_ref.faa", [(ROS_D_REF, rd)])
    all_input = [Path(p) for p in args.inputs]
    kept, audit = [], []
    seen_hash = {hashlib.sha256(rc.encode()).hexdigest(): ROS_C_REF}
    rd_hash = hashlib.sha256(rd.encode()).hexdigest()
    total = 0
    ids = set()
    for src in all_input:
        src_hash = sha(src)
        for header, seq in read_fasta(src):
            total += 1
            raw_accession = id_of(header)
            seqhash = hashlib.sha256(seq.encode()).hexdigest()
            invalid_frac = sum(c not in AA20 for c in seq) / len(seq)
            state, uid = "", ""
            if any(x in seq for x in "-."):
                state = "gaps_in_raw_input"  # guarded by read_fasta unless aligned=True
            elif seqhash == rd_hash:
                state = "exact_RosD_paralog_excluded"
            elif seqhash in seen_hash:
                state = "exact_duplicate_of:" + seen_hash[seqhash]
            elif raw_accession in ids:
                state = "accession_repeated_different_or_new_sequence_review"
            else:
                uid = f"RosC_H{len(kept) + 1:06d}"
                state = "unique_candidate"
                kept.append((uid, seq))
                seen_hash[seqhash] = uid
                ids.add(raw_accession)
            audit.append(dict(source_file=str(src), source_sha256=src_hash, original_accession=raw_accession,
                              original_header=header, candidate_id=uid, sequence_length=len(seq),
                              sequence_sha256=seqhash, ambiguous_fraction=round(invalid_frac, 6), status=state))
    if not kept:
        raise ValueError("No nonduplicate new candidate proteins")
    write_fasta(out / "candidates_unique.faa", kept)
    cols = ["source_file", "source_sha256", "original_accession", "original_header", "candidate_id",
            "sequence_length", "sequence_sha256", "ambiguous_fraction", "status"]
    write_tsv(out / "candidate_index.tsv", audit, cols)
    json_save(out / "normalize_summary.json", dict(created_utc=get_time(), input_rows=total,
           unique_candidates=len(kept), rosC_reference_sha256=hashlib.sha256(rc.encode()).hexdigest(),
           rosD_reference_sha256=hashlib.sha256(rd.encode()).hexdigest(),
           sources=[dict(file=str(p),sha256=sha(p)) for p in all_input], counts=dict(Counter(r["status"].split(":")[0] for r in audit))))
    print(f"NORMALIZED: {total} raw rows -> {len(kept)} unique candidates in {out}")


def best_blast_hits(path):
    out = {}
    with Path(path).open("r", encoding="utf-8") as f:
        for ln, line in enumerate(f, 1):
            if not line.strip():
                continue
            tokens = line.rstrip("\n").split("\t")
            if len(tokens) != len(BLAST_COLS):
                raise ValueError(f"BLAST TSV row {ln}: expected {len(BLAST_COLS)} columns, got {len(tokens)}; do not use downloaded CSV as local schema")
            row = dict(zip(BLAST_COLS, tokens))
            subj = row["sseqid"]
            row["pident"] = float(row["pident"])
            row["evalue"] = float(row["evalue"])
            row["bitscore"] = float(row["bitscore"])
            row["qcovs"] = float(row["qcovs"])
            row["ppos"] = float(row["ppos"])
            row["qstart"] = int(row["qstart"])
            row["qend"] = int(row["qend"])
            row["span_coverage_pct"] = 100 * (abs(row["qend"] - row["qstart"]) + 1) / (405 if "RosC_REF_" in row["qseqid"] else 403)
            if subj not in out or (row["bitscore"], -row["evalue"]) > (out[subj]["bitscore"], -out[subj]["evalue"]):
                out[subj] = row
    return out


def classify(rosC, rosD, seq, c_threshold=1.05):
    if not rosC:
        return "exclude_no_RosC_hit", ["no_RosC_hit"]
    reasons = []
    if not 25 <= rosC["pident"] <= 95:
        reasons.append("identity_outside_25_to_95")
    if rosC["span_coverage_pct"] < 70:
        reasons.append("best_HSP_span_below_70_percent")
    if rosC["qcovs"] < 70:
        reasons.append("true_local_qcovs_below_70_percent")
    if rosC["evalue"] > 1e-20:
        reasons.append("Evalue_above_1e-20")
    if not 0.75 <= len(seq) / 405 <= 1.25:
        reasons.append("length_ratio_outside_0.75_to_1.25")
    if sum(c not in AA20 for c in seq) / len(seq) > 0.01:
        reasons.append("ambiguous_gt_1_percent")
    if reasons:
        return "exclude_numeric", reasons
    if rosD:
        if rosD["bitscore"] > rosC["bitscore"] * c_threshold:
            return "review_RosD_preferred", ["RosD_bitscore_above_RosC_by_gt_5pct"]
        if rosC["bitscore"] <= rosD["bitscore"] * c_threshold:
            return "review_paralog_ambiguous", ["RosC_vs_RosD_bitscores_within_5pct_margin"]
    return "retain_provisional_RosC_preferred", []


def command(cmd, logfile, output=None):
    with Path(logfile).open("w", encoding="utf-8") as log:
        log.write("COMMAND: " + " ".join(map(str, cmd)) + "\n")
        log.flush()
        if output:
            with Path(output).open("w", encoding="utf-8") as fh:
                subprocess.run(cmd, stdout=fh, stderr=log, check=True)
        else:
            subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=True)


def screen(args):
    intake = Path(args.intake)
    out = fresh_out(args.out)
    cand = read_fasta(intake / "candidates_unique.faa")
    seqs = {id_of(h): s for h, s in cand}
    index = {}
    with (intake / "candidate_index.tsv").open("r", encoding="utf-8-sig", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            if row["candidate_id"]:
                index[row["candidate_id"]] = row
    for binary in ("makeblastdb", "blastp"):
        if not shutil.which(binary):
            raise EnvironmentError(f"BLAST+ executable missing: {binary}")
    db = out / "candidate_db"
    command(["makeblastdb", "-in", str(intake / "candidates_unique.faa"),
             "-dbtype", "prot", "-parse_seqids", "-out", str(db)], out / "makeblastdb.log")
    for q, basename in (("rosc_ref.faa", "RosC_vs_candidates"), ("rosd_ref.faa", "RosD_vs_candidates")):
        cmd = ["blastp", "-query", str(intake / q), "-db", str(db), "-seg", "yes",
               "-num_threads", str(args.threads), "-evalue", "1e-20",
               "-max_target_seqs", str(len(cand)), "-outfmt", "6 " + BLAST_FIELDS,
               "-out", str(out / (basename + ".tsv"))]
        command(cmd, out / (basename + ".log"))
    hits_c = best_blast_hits(out / "RosC_vs_candidates.tsv")
    hits_d = best_blast_hits(out / "RosD_vs_candidates.tsv")
    audit, yes, pending, no = [], [], [], []
    for uid, seq in cand:
        c = hits_c.get(uid)
        d = hits_d.get(uid)
        status, reasons = classify(c, d, seq)
        row = {"candidate_id": uid, "original_accession": index[uid]["original_accession"],
               "source_file": index[uid]["source_file"], "length": len(seq),
               "RosC_pident": round(c["pident"], 3) if c else "",
               "RosC_qcovs": round(c["qcovs"], 3) if c else "",
               "RosC_ppos": round(c["ppos"], 3) if c else "",
               "RosC_best_HSP_span_pct": round(c["span_coverage_pct"], 3) if c else "",
               "RosC_evalue": c["evalue"] if c else "", "RosC_bitscore": c["bitscore"] if c else "",
               "RosD_bitscore": d["bitscore"] if d else "", "RosD_qcovs": d["qcovs"] if d else "",
               "status": status, "reasons": ";".join(reasons), "BGC_status": "not_reviewed",
               "orthology_status": "not_established"}
        audit.append(row)
        if status == "retain_provisional_RosC_preferred":
            yes.append((uid, seq))
        elif status.startswith("review_"):
            pending.append((uid, seq))
        else:
            no.append((uid, seq))
    write_tsv(out / "screen_audit.tsv", audit, list(audit[0]))
    rc = one_reference(intake / "rosc_ref.faa", "RosC", 405, ANCHORS)
    write_fasta(out / "rosc_provisional_plus_ref.faa", [(ROS_C_REF, rc)] + yes)
    if pending:
        write_fasta(out / "paralog_ambiguous_for_review.faa", pending)
    if no:
        write_fasta(out / "excluded_numeric.faa", no)
    js = dict(completed_utc=get_time(), input_candidates=len(cand),
              auto_provisional_RosC=len(yes), manual_review=len(pending),
              numerical_or_nohit_excluded=len(no), statuses=dict(Counter(r["status"] for r in audit)),
              coverage_definition="local BLAST qcovs separate from ppos; best-HSP span also required",
              label_scope="provisional protein similarity; RosC orthology/BGC NOT established",
              settings=dict(identity_percent=[25, 95], reference_span_pct_min=70, qcovs_pct_min=70,
                            evalue_max=1e-20, length_ratio=[0.75, 1.25], ambiguity_max=0.01,
                            RosC_RosD_bit_score_margin=0.05, BLAST_FIELDS=BLAST_FIELDS))
    json_save(out / "screen_summary.json", js)
    print(f"SCREEN: {len(yes)} provisional RosC; {len(pending)} review; {len(no)} excluded")
    if not yes:
        print("No provisional RosC candidates; stop before MSA", file=sys.stderr)


def process_alignment(msa_path, reference_path):
    al = [(id_of(h), seq.replace(".", "-")) for h, seq in read_fasta(msa_path, aligned=True)]
    if len(al) != len({rid for rid, _ in al}):
        raise ValueError("Duplicate MSA identifiers")
    widths = {len(seq) for _, seq in al}
    if len(widths) != 1:
        raise ValueError("MSA rows differ in length")
    refseq = one_reference(reference_path, "RosC", 405, {**ANCHORS, 107: "P", 176: "L"})
    refaligned = dict(al).get(ROS_C_REF)
    if not refaligned:
        raise ValueError("RosC focus ID is absent")
    focuscols = [i for i, char in enumerate(refaligned) if char not in "-."]
    if "".join(refaligned[i] for i in focuscols) != refseq:
        raise ValueError("RosC ref sequence changed in the MSA")
    seqs = [(rid, "".join(seq[i] for i in focuscols)) for rid, seq in al]
    seqs.sort(key=lambda x: (x[0] != ROS_C_REF, x[0]))
    positions = set(range(1, len(refseq) + 1))
    excluded = []
    retained = []
    for rid, seq in seqs:
        failures = [f"{aa}{pos}_mismatch_or_gap" for pos, aa in ANCHORS.items() if seq[pos-1] != aa]
        cov = sum(c in AA20 for c in seq) / len(refseq)
        if cov < 0.7:
            failures.append("reference_focus_coverage_below_0.7")
        if rid == ROS_C_REF:
            if failures:
                raise ValueError("Reference failed fixed anchor/coverage checks")
            retained.append((rid, seq))
        elif failures:
            excluded.append(dict(sequence_id=rid, reason=";".join(failures), focus_coverage=cov))
        else:
            retained.append((rid, seq))
    if len(retained) < 2:
        raise ValueError("Only RosC reference remains after anchor/coverage QC; stop")
    lastmask = None
    for iteration in range(20):
        # Mask positions by occupancy, then remove projected duplicates and coverage failures.
        occ = [sum(seq[i] in AA20 for _, seq in retained) / len(retained) for i in range(len(refseq))]
        mask = tuple(i for i in range(len(refseq)) if occ[i] >= 0.7)
        if len(mask) < 100:
            raise ValueError("<100 reference positions remain; inspect homolog scope and MSA")
        seen = {}
        new = []
        for rid, seq in retained:
            projected = "".join(seq[i] for i in mask)
            cov = sum(c in AA20 for c in projected) / len(mask)
            if rid != ROS_C_REF and cov < 0.7:
                excluded.append(dict(sequence_id=rid, reason="model_coverage_below_0.7", focus_coverage=cov))
                continue
            if projected in seen:
                excluded.append(dict(sequence_id=rid, reason="exact_projected_focus_duplicate_of:" + seen[projected], focus_coverage=cov))
                continue
            seen[projected] = rid
            new.append((rid, seq))
        if [x[0] for x in new] == [x[0] for x in retained] and mask == lastmask:
            retained = new
            break
        retained, lastmask = new, mask
        if len(retained) < 2:
            raise ValueError("No diverse model sequences remain")
    else:
        raise RuntimeError("QC did not stabilize in 20 iterations")
    occ = [sum(seq[i] in AA20 for _, seq in retained) / len(retained) for i in range(len(refseq))]
    mask = tuple(i for i in range(len(refseq)) if occ[i] >= 0.7)
    model = [(rid, "".join(seq[i] for i in mask)) for rid, seq in retained]
    if len({s for _, s in model}) != len(model):
        raise AssertionError("Final focus model contains exact duplicates")
    for pos in ANCHORS:
        if (pos - 1) not in mask:
            raise ValueError(f"Model lost motif anchor {pos}")
    column_map = []
    for p in range(1, len(refseq) + 1):
        k = p-1
        col = mask.index(k)+1 if k in mask else ""
        column_map.append(dict(reference_position=p, reference_aa=refseq[k],
                               full_msa_column=focuscols[k]+1,
                               final_occupancy=round(occ[k], 6),
                               model_column=col, status="retained" if col else "filtered_low_occupancy",
                               benchmark_flag=int(p in BENCHMARKS), motif_flag=int(p in ANCHORS)))
    return model, column_map, excluded, dict(full_msa_length=len(refaligned),
        initial_rows=len(seqs), final_rows=len(model), model_length=len(mask),
        RosC_positions={str(k):refseq[k-1] for k in {**ANCHORS, **BENCHMARKS}})


def calc_neff(model, theta=0.8, min_shared=0.7):
    n = len(model)
    L = len(model[0][1]); min_count = min_shared * L
    neighbors = [1]*n
    chars = [s for _, s in model]
    for i in range(n):
        ai = chars[i]
        for j in range(i+1, n):
            aj = chars[j]
            shared = identical = 0
            for a,b in zip(ai, aj):
                if a in AA20 and b in AA20:
                    shared += 1
                    if a == b:
                        identical += 1
            if shared >= min_count and identical / shared >= theta:
                neighbors[i] += 1
                neighbors[j] += 1
    weights = [1/x for x in neighbors]
    return neighbors, weights, sum(weights)


def msa_neff(args):
    out = Path(args.out)
    mafft_dir = out / "03_msa"
    prepare_dir = out / "04_prepare"
    qc_dir = out / "05_qc"
    if any(p.exists() for p in (mafft_dir, prepare_dir, qc_dir)):
        raise FileExistsError("Stages 03/04/05 already exist, use a fresh --out RUN")
    if not shutil.which("mafft"):
        raise EnvironmentError("MAFFT executable unavailable")
    cand = read_fasta(args.fasta)
    if len(cand) < 2:
        raise ValueError("Need RosC + at least one candidate")
    mafft_dir.mkdir(parents=True)
    prepare_dir.mkdir(parents=True)
    qc_dir.mkdir(parents=True)
    opts = ["--localpair", "--maxiterate", "1000"] if len(cand) <= 200 else ["--auto"]
    cmd = ["mafft", *opts, "--thread", str(args.threads), str(args.fasta)]
    command(cmd, mafft_dir / "mafft.log", output=mafft_dir / "RosC_full_MSA.faa")
    model, mapping, excluded, qc = process_alignment(mafft_dir / "RosC_full_MSA.faa", args.reference)
    write_fasta(prepare_dir / "focus_cov70.faa", model)
    write_tsv(prepare_dir / "column_map.tsv", mapping,
              ["reference_position", "reference_aa", "full_msa_column", "final_occupancy", "model_column", "status", "benchmark_flag", "motif_flag"])
    write_tsv(qc_dir / "exclusion_audit.tsv", excluded, ["sequence_id", "reason", "focus_coverage"])
    if len(model) > args.max_naive_weights_n:
        raise ValueError(f"N={len(model)} exceeds tested pure-Python weighting cap={args.max_naive_weights_n}; use optimized project weighting implementation and record change")
    neighbors, weights, neff = calc_neff(model)
    with (prepare_dir / "weights.txt").open("w", encoding="utf-8") as f:
        for w in weights:
            f.write(f"{w:.15f}\n")
    write_tsv(prepare_dir / "sequence_weights.tsv", [
       dict(sequence_id=row[0],neighbor_count=neighbors[i],weight=f"{weights[i]:.15f}",
            model_coverage=round(sum(x in AA20 for x in row[1])/len(row[1]),5))
       for i, row in enumerate(model)], ["sequence_id", "neighbor_count", "weight", "model_coverage"])
    L=qc["model_length"]
    status = ("depth_target_met_biology_unvalidated" if neff/L>=0.3 else
              "below_planning_target")
    manifest = dict(analysis_id=out.name, generated_utc=get_time(), stage="MSA Neff only", status=status,
          reference_id=ROS_C_REF, N=qc["final_rows"], L=L,
          Neff=neff, Neff_over_L=neff/L, planning_threshold_0_3=0.3,
          theta=0.8, minimum_jointly_observed_fraction=0.7, self_included=True,
          weight_formula="1 / number_of_neighbor_sequences",
          estimated_model_scope="provisional RosC-preferred P450 sequences; NOT confirmed orthologs",
          reference_motif_anchors=ANCHORS, benchmark_positions=BENCHMARKS,
          run_MI_or_DCA=False, mafft_command=cmd, qc=qc,
          hashes={str(p.relative_to(out)):sha(p) for p in [mafft_dir / "RosC_full_MSA.faa", prepare_dir / "focus_cov70.faa",prepare_dir / "column_map.tsv",prepare_dir / "weights.txt"]})
    json_save(qc_dir / "Neff_QC_summary.json", manifest)
    print(f"DONE: N={len(model)}, L={L}, Neff={neff:.6f}, Neff/L={neff/L:.6f} ; {status}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    subs = parser.add_subparsers(dest="task", required=True)
    n=subs.add_parser("normalize", help="build exact-unique candidate set; never edits downloads")
    n.add_argument("--rosc", required=True)
    n.add_argument("--rosd", required=True)
    n.add_argument("--inputs", nargs="+", required=True)
    n.add_argument("--out", required=True)
    n.set_defaults(func=normalize)
    s=subs.add_parser("screen", help="local BLAST RosC and RosD against candidates")
    s.add_argument("--intake", required=True)
    s.add_argument("--out", required=True)
    s.add_argument("--threads", type=int, default=4)
    s.set_defaults(func=screen)
    m=subs.add_parser("msa-neff", help="MAFFT + RosC-focused motif QC and Neff")
    m.add_argument("--fasta", required=True)
    m.add_argument("--reference", required=True)
    m.add_argument("--out", required=True)
    m.add_argument("--threads", type=int, default=4)
    m.add_argument("--max-naive-weights-n", type=int, default=1500)
    m.set_defaults(func=msa_neff)
    args=parser.parse_args()
    try:
        args.func(args)
    except Exception as e:
        print(f"ERROR: {type(e).__name__}: {e}", file=sys.stderr)
        sys.exit(2)

if __name__ == "__main__":
    main()
