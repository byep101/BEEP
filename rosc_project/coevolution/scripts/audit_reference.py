"""Validate frozen RosC/RosD source records before stage-one processing."""
from pathlib import Path
import argparse
import datetime as dt
import hashlib
import json
import platform
import subprocess
import xml.etree.ElementTree as ET
import zipfile
from Bio import SeqIO
import Bio


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--run', type=Path, required=True)
    a = p.parse_args()
    project = Path(__file__).resolve().parents[2]
    raw = project / 'data/raw/ncbi'
    out = a.run / '00_reference'
    gbpath = raw / 'AB740326.1_RosC_RosD_Micromonospora_rosaria_IFO13697.gb'
    gb = SeqIO.read(gbpath, 'genbank')
    refs = {}
    for name, acc, length in [('RosC', 'BAM35932.1', 405), ('RosD', 'BAM35933.1', 403)]:
        fasta = raw / f'{acc}_{name}_Micromonospora_rosaria_IFO13697.fasta'
        rec = SeqIO.read(fasta, 'fasta')
        seq = str(rec.seq)
        feature = next(f for f in gb.features if f.type == 'CDS' and f.qualifiers.get('protein_id') == [acc])
        translation = feature.qualifiers['translation'][0]
        translated_dna = str(feature.extract(gb.seq).translate(table=11, cds=True))
        assert len(seq) == length and seq == translation == translated_dna
        assert set(seq) <= set('ACDEFGHIKLMNPQRSTVWY')
        identifier = 'RosC_REF_BAM35932.1' if name == 'RosC' else 'RosD_CONTROL_BAM35933.1'
        (out / f'{name}_reference.faa').write_text(f'>{identifier}\n{seq}\n')
        refs[name] = dict(accession=acc, length=len(seq), analysis_id=identifier,
                          sequence_sha256=hashlib.sha256(seq.encode()).hexdigest(),
                          source_path=str(fasta), source_sha256=sha(fasta),
                          source_genbank_sha256=sha(gbpath), cds_location=str(feature.location),
                          matches_genbank_translation=True, matches_cds_translation=True)
        if name == 'RosC':
            positions = {107: 'P', 176: 'L', 248: 'S', 254: 'S', 277: 'V', 283: 'E', 286: 'R', 319: 'I', 354: 'C'}
            assert all(seq[pos-1] == aa for pos, aa in positions.items())
            refs[name]['verified_residues'] = {str(pos): seq[pos-1] for pos in positions}
    env = dict(platform=platform.platform(), python=platform.python_version(), biopython=Bio.__version__)
    for exe, flag in [('mafft', '--version'), ('blastp', '-version'), ('makeblastdb', '-version')]:
        r = subprocess.run([exe, flag], capture_output=True, text=True, check=True)
        env[exe] = (r.stdout + r.stderr).strip()
    manual = out / 'operation_manual_v1.0.docx'
    with zipfile.ZipFile(manual) as z:
        x = ET.fromstring(z.read('word/document.xml'))
    ns = {'w': 'http://schemas.openxmlformats.org/wordprocessingml/2006/main'}
    paragraphs = [''.join(t.text or '' for t in p.iterfind('.//w:t', ns)) for p in x.iterfind('.//w:p', ns)]
    (out / 'operation_manual_extracted.txt').write_text('\n'.join(paragraphs) + '\n', encoding='utf-8')
    report = dict(status='PASS', verified_utc=dt.datetime.now(dt.timezone.utc).isoformat(),
                  client_date='2026-11-16', references=refs, environment=env,
                  manual_sha256=sha(manual),
                  source_split='Reference: M. rosaria / AB740326.1. MIBiG: M. carbonacea / CP058322.1; not interchangeable.',
                  observation_residues_not_hard_filters=[107, 176, 248, 254, 277, 319])
    (out / 'reference_validation.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps(report, indent=2))


if __name__ == '__main__':
    main()
