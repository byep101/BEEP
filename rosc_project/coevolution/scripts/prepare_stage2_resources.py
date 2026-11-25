"""Prepare official IQ-TREE archive and probe public IPG without shell URL parsing."""
from pathlib import Path
import hashlib,json,subprocess,tarfile,urllib.request
ROOT=Path(__file__).resolve().parents[3]
RUN=ROOT/'rosc_project/coevolution/round2_alignment_phylogeny_20261124'
archive=RUN/'provenance/iqtree-2.4.0-Linux-intel.tar.gz'
dest=RUN/'tools'
dest.mkdir(exist_ok=True)
with tarfile.open(archive) as tf:
    for member in tf.getmembers():
        target=(dest/member.name).resolve()
        if not target.is_relative_to(dest.resolve()) or member.issym() or member.islnk():
            raise ValueError('Unsafe archive member')
    tf.extractall(dest)
binary=next(dest.rglob('iqtree2'))
version=subprocess.check_output([str(binary),'-version'],stderr=subprocess.STDOUT,text=True)
(RUN/'provenance/iqtree_tool.json').write_text(json.dumps(dict(
    url='https://github.com/iqtree/iqtree2/releases/download/v2.4.0/iqtree-2.4.0-Linux-intel.tar.gz',
    archive_sha256=hashlib.sha256(archive.read_bytes()).hexdigest(),
    binary_sha256=hashlib.sha256(binary.read_bytes()).hexdigest(), binary=str(binary),version=version),indent=2)+'\n')
print(version)
url='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=protein&id=WP_132399640.1&rettype=ipg&retmode=text'
with urllib.request.urlopen(url,timeout=45) as r:
    data=r.read()
(RUN/'provenance/ipg_probe.tsv').write_bytes(data)
print(data[:3500].decode())
