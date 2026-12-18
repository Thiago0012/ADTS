"""Reproduce the same raw evidence volumes from the original raw tree."""
from pathlib import Path
import hashlib, zipfile, os, sys
base=Path(os.environ['LAB'])/'raw'
out=base.parent/'archives'
out.mkdir(exist_ok=True)
rows=[]
groups='controls torsion transfer bridge audit'.split()
if not sys.argv[1:]:assert set(groups)=={p.name for p in base.iterdir()}
for group in groups:
    archive=out/f'IM01_{group}.zip'
    if sys.argv[1:] and group not in sys.argv[1:]:continue
    with zipfile.ZipFile(archive,'w') as z:
        for p in sorted((base/group).rglob('*')):
            if not p.is_file():continue
            assert not p.is_symlink()
            rel=p.relative_to(base).as_posix()
            b=p.read_bytes()
            z.writestr(zipfile.ZipInfo(rel),b,compress_type=zipfile.ZIP_DEFLATED)
            rows.append(hashlib.sha256(b).hexdigest()+'  '+rel+'\n')
    with zipfile.ZipFile(archive) as z:
        assert z.testzip() is None
        print(archive.name,len(z.namelist()),archive.stat().st_size)
if not sys.argv[1:]:(out/'IM01_SHA256SUMS.txt').write_text(''.join(rows))
