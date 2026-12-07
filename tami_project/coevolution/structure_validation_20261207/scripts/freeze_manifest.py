"""Write and verify hashes for this run; omit bytecode caches and the manifest itself."""
import hashlib
import re
from pathlib import Path

RUN=Path(__file__).resolve().parents[1]


def main():
    for match in re.finditer(r'\]\(([^)]+)\)',(RUN/'README.md').read_text(encoding='utf-8')):
        target=match.group(1)
        if '://' not in target:assert (RUN/target).is_file(),target
    paths=sorted(p for p in RUN.rglob('*') if p.is_file() and '__pycache__' not in p.parts
                 and p.name!='SHA256SUMS.txt' and p.suffix!='.pyc')
    records=[hashlib.sha256(p.read_bytes()).hexdigest()+'  '+p.relative_to(RUN).as_posix() for p in paths]
    manifest=RUN/'SHA256SUMS.txt'
    manifest.write_text('\n'.join(records)+'\n',encoding='utf-8')
    for line in manifest.read_text(encoding='utf-8').splitlines():
        expected,rel=line.split('  ',1)
        assert hashlib.sha256((RUN/rel).read_bytes()).hexdigest()==expected,rel
    print(f'Manifest verified: {len(paths)} files; all local report links resolved.')


if __name__=='__main__':main()
