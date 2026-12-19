"""Build both archives from the audited checkout, without invoking ADTS."""
import ast,sys,os,shutil,subprocess,json,tarfile,gzip,zipfile,tempfile,re
from audit import Path,audit,sha
src=Path(__file__).resolve().parent
base=src.parents[1]
def write(p,a):p.write_text(json.dumps(a,indent=2,sort_keys=True)+'\n')
def once(s,a,b):
    if s.count(a)!=1:raise ValueError('review adapter '+a)
    return s.replace(a,b)
def prepare(dest,version,rev):
    if any(subprocess.call(['git','diff','--quiet',rev,'--',p],cwd=base) for p in ('research','engine')):
        raise ValueError('Source differs from designated revision')
    inv=audit(base)
    unknown=set(inv['external'])-{'numpy','scipy','threadpoolctl','numba','llvmlite','dftd3'}
    if unknown:raise ValueError(unknown)
    for name in ['bin','docs','examples','slurm']:
        shutil.copytree(src/name,dest/name)
    for name in ['install','install.py','requirements.txt','WHEELS.sha256']:
        shutil.copyfile(src/name,dest/name)
    for name in ['bin/adts','install','slurm/npad.sbatch']:(dest/name).chmod(0o755)
    r=dest/'share';r.mkdir()
    inv['cache_flags']={};inv['changes']={}
    for name,digest in inv['included'].items():
        target=dest/'lib'/name
        target.parent.mkdir(parents=True,exist_ok=True)
        s=(base/name).read_text()
        # Recursive Hermite R and every caller must retain the upstream JIT policy.
        allowed={'gaussian.py':{'herm','overlap','kinetic','coeffs','boysvec'},
                 'gaussian_r5.py':{'herm','overlap','kinetic','coeffs','boysvec'},
                 'eri_kernel_r19.py':{'prepare_pairs'},'eri_kernel_r312.py':{'boys_into','boysvec'},
                 'grid_kernel_r17.py':{'prepare_points','prepare_ao_hessian'}}
        flags=allowed.get(Path(name).name,set())
        if flags:
            lines=s.splitlines(True);tree=ast.parse(s);changed=[]
            for fn in tree.body:
                if isinstance(fn,ast.FunctionDef) and fn.name in flags:
                    dec=fn.decorator_list[0];i=dec.lineno-1
                    if '@njit(cache=False' in lines[i]:
                        lines[i]=lines[i].replace('cache=False','cache=True')
                        next(k for k in dec.keywords if k.arg=='cache').value.value=True
                        changed.append(fn.name)
            s=''.join(lines)
            if ast.dump(ast.parse(s))!=ast.dump(tree):raise ValueError('JIT audit '+name)
            if changed:inv['cache_flags'][name]=changed
        if name=='research/im01/run.py':
            s=once(s,'from workflow import workflow,restore,multi','')
            s=once(s,'    if args.from_ts and task', "    if task!='engrad':from workflow import workflow,restore,multi\n    if args.from_ts and task")
            s=once(s,"JobResources(d['memory_mib'],folder,d['block'])",
                   "JobResources(d['memory_mib'],Path(__import__('os').environ['ADTS_SCRATCH']),d['block'])")
        target.write_text(s)
        if sha(target)!=digest:inv['changes'][name]=sha(target)
    shutil.copyfile(src/'cli.py',dest/'lib/cli.py')
    write(r/'inventory.json',inv)
    write(r/'release.json',dict(version=version,base=rev,platform='Linux x86_64',profile='PD01 experimental'))
    paths=sorted(p for p in dest.rglob('*') if p.is_file())
    (dest/'SHA256SUMS').write_text(''.join(sha(p)+'  '+p.relative_to(dest).as_posix()+'\n' for p in paths))
    for p in paths:p.chmod(0o755 if p.stat().st_mode&0o111 else 0o644)
def build(output,version,rev):
    output.mkdir(exist_ok=True,parents=True)
    tag=f'ADTS-{version}-Linux-x86_64'
    with tempfile.TemporaryDirectory() as tmp:
        dest=Path(tmp)/tag;prepare(dest,version,rev)
        with open(output/(tag+'.tar.gz'),'wb') as f,gzip.GzipFile(filename='',fileobj=f,mode='wb',mtime=0) as g,tarfile.open(fileobj=g,mode='w|') as t,zipfile.ZipFile(output/(tag+'.zip'),'w') as z:
            for p in sorted(dest.rglob('*')):
                if not p.is_file():continue
                name=p.relative_to(dest.parent).as_posix()
                a=t.gettarinfo(str(p),name);a.mtime=a.uid=a.gid=0;a.uname=a.gname=''
                with p.open('rb') as stream:t.addfile(a,stream)
                b=zipfile.ZipInfo(name);b.external_attr=p.stat().st_mode<<16
                z.writestr(b,p.read_bytes(),compress_type=zipfile.ZIP_DEFLATED,compresslevel=9)
        print(tag,len(list(dest.rglob('*.py'))))
if __name__=='__main__':
    version,rev=json.loads((src/'version.json').read_text())
    if not re.fullmatch('[0-9.]+',version) or not re.fullmatch('[a-f0-9]{40}',rev):raise ValueError('version lock')
    build(Path(sys.argv[1]).resolve(),version,rev)
