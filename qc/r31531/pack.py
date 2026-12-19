"""Deterministic evidence set. No execution of scientific jobs."""
import hashlib,tarfile,zipfile,json,os,subprocess,sys
from pathlib import Path
base=Path(__file__).resolve().parents[2];lab=Path(os.environ['LAB'])
def sha(b):return hashlib.sha256(b).hexdigest()
def git(*args):return subprocess.check_output(['git',*args],cwd=base,text=True).strip()
def collect(d):
    for f in sorted(d.rglob('*')):
        if f.is_file():
            assert not f.is_symlink()
            yield f
def dataset():
    files={f.relative_to(lab).as_posix():f for f in collect(lab/'raw')}
    for pattern in ['v1.py','v2.py','silicon.log','bridge.log','lane.log','stress.log','epochs.log','train.log']:
        p=lab/pattern
        if p.is_file():files['history/'+pattern]=p
    return files
def compact():
    files=dataset()
    with tarfile.open(lab/'raw.tar.xz','w:xz',preset=5) as archive:
        for path,f in sorted(files.items()):
            entry=tarfile.TarInfo(path);entry.size=f.stat().st_size;entry.mode=0o644
            with f.open('rb') as stream:archive.addfile(entry,stream)
    with tarfile.open(lab/'raw.tar.xz','r:xz') as a:
        for t in a:assert sha(a.extractfile(t).read())==sha(files.pop(t.name).read_bytes())
        assert not files
def export():
    commit=git('rev-parse','HEAD')
    assert not git('status','--porcelain')
    assert commit+'\trefs/heads/research/r31531-optts-math' in (lab/'remote.txt').read_text()
    files=dataset()
    for p in git('ls-files','qc/r31531','research/r31531','research/im01/run.py','research/r3153/portfolio.py').splitlines():
        if not p.endswith('.tar.xz'):files[p]=base/p
    for p in ['COMMIT.txt','remote.txt','R31531.diff','R31531.bundle']:files[p]=lab/p
    dest=lab/'R31531_evidence.zip'
    sums=lab/'SHA256SUMS.txt'
    with zipfile.ZipFile(dest,'w') as z,sums.open('w') as manifest:
        for path,f in sorted(files.items()):
            b=f.read_bytes()
            z.writestr(zipfile.ZipInfo(path),b,compress_type=zipfile.ZIP_DEFLATED,compresslevel=6)
            print(sha(b)+'  '+path,file=manifest)
    with zipfile.ZipFile(dest) as z:
        assert z.testzip() is None and len(z.namelist())==len(files)
        for k,v in files.items():assert sha(z.read(k))==sha(v.read_bytes())
    m=dict(commit=commit,base=git('rev-parse','HEAD^'),branch=git('branch','--show-current'),
           files=len(files),raw=len(dataset()),relay='4252d7e0-0154-4a32-a5cd-0ae2ff1d89a6',
           sha256={p.name:sha(p.read_bytes()) for p in [dest,sums,lab/'R31531.bundle',lab/'R31531.diff',lab/'raw.tar.xz']})
    (lab/'MANIFEST.json').write_text(json.dumps(m,indent=2)+'\n')
    print(m)
if __name__=='__main__':
    if sys.argv[1]=='compact':compact()
    elif sys.argv[1]=='export':export()
    else:raise ValueError('mode')
