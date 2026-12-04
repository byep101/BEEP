"""Download fixed Pfam release with independent HTTP ranges and published MD5."""
import concurrent.futures
import gzip
import hashlib
import json
import subprocess
from datetime import datetime, timezone
from pathlib import Path

DEST = Path(__file__).resolve().parents[1] / 'resources/pfam37'
URL = 'http://ftp.ebi.ac.uk/pub/databases/Pfam/releases/Pfam37.0/Pfam-A.hmm.gz'
SIZE = 310495632
MD5 = '8272c3f18626bc300ed7cc00e86bad40'


def get_part(i):
    first = SIZE*i//8
    last = SIZE*(i+1)//8-1
    target = DEST/f'part_{i:02d}'
    if target.exists() and target.stat().st_size == last-first+1:
        return target
    with (DEST/f'part_{i:02d}.log').open('w') as log:
        subprocess.run(['curl','-fL','--connect-timeout','20','--max-time','900',
                        '--retry','2','--range',f'{first}-{last}',URL,'-o',str(target)],
                       stdout=log,stderr=log,check=True)
    if target.stat().st_size != last-first+1:
        raise ValueError(f'Wrong range size {i}')
    print('Range complete',i,flush=True)
    return target


def main():
    DEST.mkdir(exist_ok=True,parents=True)
    subprocess.run(['curl','-fL','--max-time','30',URL.rsplit('/',1)[0]+'/md5_checksums',
                    '-o',str(DEST/'md5_checksums')],check=True)
    assert f'{MD5}  Pfam-A.hmm.gz' in (DEST/'md5_checksums').read_text()
    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as pool:
        paths = list(pool.map(get_part,range(8)))
    final = DEST/'Pfam-A.hmm.gz'
    partial = DEST/'Pfam-A.hmm.gz.assembling'
    h = hashlib.md5()
    s = hashlib.sha256()
    with partial.open('wb') as out:
        for path in paths:
            with path.open('rb') as inp:
                while data := inp.read(1024*1024):
                    out.write(data);h.update(data);s.update(data)
    if partial.stat().st_size != SIZE or h.hexdigest()!=MD5:
        raise ValueError('Official release size/MD5 mismatch')
    with gzip.open(partial,'rb') as f:
        while f.read(1024*1024):
            pass
    partial.replace(final)
    (DEST/'provenance.json').write_text(json.dumps(dict(url=URL,release='37.0',bytes=SIZE,
        expected_md5=MD5,verified_md5=h.hexdigest(),sha256=s.hexdigest(),gzip_integrity='PASS',
        completed_utc=datetime.now(timezone.utc).isoformat()),indent=2)+'\n')
    print('Pfam37 complete; MD5 and gzip integrity verified',flush=True)


if __name__ == '__main__':
    main()
