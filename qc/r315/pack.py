"""Reproducible raw archive with paths relative to the campaign scratch root."""
import hashlib,zipfile,sys,os
from pathlib import Path
work=Path(os.environ.get('FAST','/dev/shm/r315'))
dest=work/'pack'
dest.mkdir(exist_ok=True)
folders=('suite','control','fd','matrix','timing','failed_points','solv','solv_tests')
source=Path(__file__).resolve().parent
def files():
    for folder in folders:
        for p in sorted((work/folder).rglob('*')):
            if p.is_file():
                assert not p.is_symlink() and not p.name.endswith('.tmp')
                yield p.relative_to(work).as_posix(),p
    for p in sorted(source.rglob('*')):
        if p.is_file() and '__pycache__' not in p.parts:yield 'qc/r315/'+p.relative_to(source).as_posix(),p
name=dest/'R315_evidence.zip'
with zipfile.ZipFile(name,'w') as z,(dest/'R315_SHA256SUMS.txt').open('w') as f:
    for k,p in files():
        data=p.read_bytes()
        f.write(hashlib.sha256(data).hexdigest()+'  '+k+'\n')
        info=zipfile.ZipInfo(k)
        info.external_attr=0o100644<<16
        z.writestr(info,data,compress_type=zipfile.ZIP_DEFLATED,compresslevel=7)
with zipfile.ZipFile(name) as z:
    assert not z.testzip()
    print(len(z.namelist()),name.stat().st_size)
