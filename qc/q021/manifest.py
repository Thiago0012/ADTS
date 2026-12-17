"""Index of tracked experimental files and of portable evidence volumes.
The manifest excludes itself, the downstream git diff and receipts.
"""
from common import *
import shutil
base='0b92bdb2cae5515b95a8eb92051b0cc2c8966555'
folder=lab/'archives'
shutil.copyfile(folder/'Q021_SHA256SUMS.txt',out/'Q021_SHA256SUMS.txt')
def info(f):return dict(sha256=sha(f),size=f.stat().st_size)
files={};external={};entries=0
for folder0 in (root/'research/q021',here):
    for f in sorted(folder0.rglob('*')):
        if not f.is_file() or f.name=='Q021_MANIFEST.json' or '__pycache__' in f.parts:continue
        files[str(f.relative_to(root))]=info(f)
records={r.split('  ',1)[1]:r.split('  ',1)[0] for r in (out/'Q021_SHA256SUMS.txt').read_text().splitlines()}
for f in sorted(folder.glob('Q021_G?.zip')):
    with zipfile.ZipFile(f) as z:
        assert z.testzip() is None
        for fn in z.namelist():assert hashlib.sha256(z.read(fn)).hexdigest()==records.pop(fn)
        entries+=len(z.namelist());external[f.name]=dict(**info(f),members=len(z.namelist()))
assert len(external)==6 and not records
sources=read(here.parent/'q02/Q02_MANIFEST.json')['external']
frozen={k:v for k,v in sources.items() if k in ['Q02_'+n+'.zip' for n in ('G4','ref','G5','G1','G3')]}
save_json(here/'Q021_MANIFEST.json',dict(base=base,branch='research/r314-q021-optts-recovery',
    session='bd009546-c1a4-4645-9e5d-d5ea15809d08',decision=read(out/'Q021_GATES.json')['decision'],
    files=files,external=external,raw_entries=entries,source_archives=frozen,
    engine_tree=subprocess.check_output(['git','rev-parse',base+':engine'],cwd=root,text=True).strip(),
    excludes=['self','post-commit receipts and diff']))
print(len(files),entries,sum(v['size'] for v in external.values()))
