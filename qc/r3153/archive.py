"""Deterministic evidence export after audit, experimental commit and remote verification."""
from pathlib import Path
import json,os,hashlib,zipfile,subprocess
root=Path(__file__).resolve().parents[2]
lab=Path(os.environ['LAB'])
stage=Path(os.environ['FAST'])
commit=(stage/'COMMIT.txt').read_text().strip()
assert (commit+'\trefs/heads/research/r3153-optts-advanced') in (stage/'remote.txt').read_text()
assert subprocess.check_output(['git','rev-parse','HEAD'],cwd=root,text=True).strip()==commit
assert not subprocess.check_output(['git','status','--porcelain'],cwd=root)
def sha(x):return hashlib.sha256(x).hexdigest()
files={}
def include(k,p):
    assert k not in files and p.is_file() and not p.is_symlink(),p
    files[k]=p
for folder,alias in [(stage/'raw','raw'),(lab/'R3153_OPTTS','specification'),(stage/'initial_wrapper','pre_hardening')]:
    for p in sorted(folder.rglob('*')):
        if p.is_file():include(alias+'/'+p.relative_to(folder).as_posix(),p)
for p in subprocess.check_output(['git','ls-files','qc/r3153','research/r3153','research/im01/run.py'],cwd=root,text=True).splitlines():include(p,root/p)
for p in sorted(lab.glob('*.log')):include('lanes/'+p.name,p)
for n in ['COMMIT.txt','remote.txt','R3153.diff','R3153.bundle','ADTS-R3153.tar.gz','portfolio_before_rechart.py']:include(n,stage/n)
archive=stage/'R3153_evidence.zip'
sums=stage/'SHA256SUMS.txt'
with zipfile.ZipFile(archive,'w',allowZip64=True) as z,sums.open('w') as f:
    for k,p in sorted(files.items()):
        b=p.read_bytes()
        z.writestr(zipfile.ZipInfo(k,(1980,1,1,0,0,0)),b,compress_type=zipfile.ZIP_DEFLATED,compresslevel=6)
        print(sha(b)+'  '+k,file=f)
with zipfile.ZipFile(archive) as z:
    assert z.testzip() is None and set(z.namelist())==set(files)
    for k,p in files.items():assert sha(z.read(k))==sha(p.read_bytes())
manifest=dict(commit=commit,base='05a73a57496baa67077cd266d1b7715c10585c57',
    branch='research/r3153-optts-advanced',relay='6a65b718-abe9-41b6-a7b4-48c6c06d8073',entries=len(files),
    raw=sum(k.startswith('raw/') for k in files),bytes_unpacked=sum(p.stat().st_size for p in files.values()),
    objects={p.name:dict(sha256=sha(p.read_bytes()),bytes=p.stat().st_size)
    for p in [archive,sums,stage/'R3153.bundle',stage/'ADTS-R3153.tar.gz',stage/'R3153.diff']})
(stage/'MANIFEST.json').write_text(json.dumps(manifest,indent=2)+'\n')
print(json.dumps(manifest))
