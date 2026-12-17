"""Deterministic raw evidence archives, no credentials or transient workspaces."""
from pathlib import Path
import hashlib, zipfile,os
base=Path(os.environ['LAB'])/'raw'
out=Path(os.environ['LAB'])/'archives'
out.mkdir(exist_ok=True)
rows=[]
groups={'controls':['G0','R22','P01','warmR22','installation.log'],
        'native':['Q01','negative','map'],'references':['ref'],'tests':['checks','initial','provenance']}
assert set(sum(groups.values(),[]))=={p.name for p in base.iterdir()}
for group,names in groups.items():
    archive=out/f'Q01_{group}.zip'
    with zipfile.ZipFile(archive,'w',compression=zipfile.ZIP_DEFLATED) as z:
        for p in sorted(base.rglob('*')):
            if p.relative_to(base).parts[0] not in names or not p.is_file():continue
            assert not p.is_symlink()
            rel=p.relative_to(base).as_posix()
            b=p.read_bytes()
            z.writestr(zipfile.ZipInfo(rel),b,compress_type=zipfile.ZIP_DEFLATED)
            rows.append(hashlib.sha256(b).hexdigest()+'  '+rel+'\n')
    with zipfile.ZipFile(archive) as z:
        assert z.testzip() is None
        print(archive.name,len(z.namelist()),archive.stat().st_size)
(out/'Q01_SHA256SUMS.txt').write_text(''.join(rows))
