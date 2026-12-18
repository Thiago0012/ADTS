"""Deterministic archival of unmodified raw calculations and the exact input set."""
import hashlib,os,zipfile
from pathlib import Path
lab=Path(os.environ['LAB'])
target=lab/'tables'
def add(z,base,prefix):
    for p in sorted(base.rglob('*')):
        assert not p.is_symlink()
        if not p.is_file():continue
        name=prefix+'/'+p.relative_to(base).as_posix()
        b=p.read_bytes()
        z.writestr(zipfile.ZipInfo(name),b,compress_type=zipfile.ZIP_DEFLATED)
        rows.append(hashlib.sha256(b).hexdigest()+'  '+name+'\n')
rows=[]
with zipfile.ZipFile(target/'IM01W_water.zip','w') as z:
    add(z,lab/'raw','raw')
    add(z,Path(__file__).resolve().parent/'inputs','inputs')
with zipfile.ZipFile(target/'IM01W_water.zip') as z:
    assert z.testzip() is None and len(rows)==len(z.namelist())
(target/'IM01W_SHA256SUMS.txt').write_text(''.join(rows))
print(len(rows))
