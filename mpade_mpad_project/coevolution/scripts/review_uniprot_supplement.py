"""New evidence-review run; exclude the experimentally annotated anditomin AndK."""
import hashlib
import importlib.util
import json
import shutil
import tempfile
from pathlib import Path

BASE=Path(__file__).resolve().parents[1]
SOURCE=BASE/'supplement_uniprot_20261204'
RUN=BASE/'supplement_uniprot_reviewed_20261204'


def main():
    spec=importlib.util.spec_from_file_location('adapter',BASE/'scripts/analyze_uniprot_supplement.py')
    adapter=importlib.util.module_from_spec(spec);spec.loader.exec_module(adapter)
    if (RUN/'analysis').exists():
        raise FileExistsError('Reviewed analysis already exists')
    RUN.mkdir(exist_ok=True)
    names=['reference.faa','reference.json','query.faa','repo_commit.txt','hits.xml','hits.faa',
           'candidate_records.json','candidate_records.tsv','sequence_audit.tsv','search.json']
    for name in names:
        dest=RUN/name
        if dest.exists():
            assert dest.read_bytes()==(SOURCE/name).read_bytes()
        else:
            shutil.copy2(SOURCE/name,dest)
    adapter.kit.table(RUN/'review.tsv',['accession','action','evidence'],[
        ['A0A097ZPE4','exclude','https://www.uniprot.org/uniprotkb/A0A097ZPE4/entry ; PMID:25216349 ; DOI:10.1021/ja508127q ; reviewed FUNCTION ECO:0000269: anditomin pathway AndK, not MPA-specific MpaD']])
    adapter.kit.dump(RUN/'derivation.json',dict(source_run=SOURCE.name,
        note='Same UniProt source pool and unchanged local BLAST XML; no new search. search.json describes the reused source search.',
        modification='exclude AndK with an explicit literature-backed review entry; all other QC unchanged',
        source_hashes={name:hashlib.sha256((SOURCE/name).read_bytes()).hexdigest() for name in names},
        adapter_sha256=hashlib.sha256((BASE/'scripts/analyze_uniprot_supplement.py').read_bytes()).hexdigest(),
        runner_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()))
    adapter.RUN=RUN
    adapter.kit.hits=adapter.local_hits
    with tempfile.TemporaryDirectory(dir=RUN) as tmp:
        out=Path(tmp)/'analysis';out.mkdir()
        result=adapter.kit.analyze(RUN,BASE/'resources/pfam37/Pfam-A.hmm.gz',out)
        out.rename(RUN/'analysis')
    print(json.dumps(result,indent=2))


if __name__=='__main__':
    main()
