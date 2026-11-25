from pathlib import Path
import urllib.request,json
ROOT=Path(__file__).resolve().parents[3]
out=ROOT/'rosc_project/coevolution/round2_alignment_phylogeny_20261124/provenance'
urls={
 'wgs_efetch_probe.gb':'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=JBKIWN010000007.1&rettype=gbwithparts&retmode=text&seq_start=53277&seq_stop=94539&strand=1',
 'wgs_ena_probe.embl':'https://www.ebi.ac.uk/ena/browser/api/embl/JBKIWN010000007.1'}
for filename,url in urls.items():
    try:
        with urllib.request.urlopen(url,timeout=30) as r:data=r.read()
        (out/filename).write_bytes(data)
        print(filename,len(data),data[:500].decode(errors='replace'),flush=True)
    except Exception as e:print(filename,str(e),flush=True)
