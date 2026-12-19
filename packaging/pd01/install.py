"""Non-privileged installation into a NEW prefix, no activation or shell edits."""
import argparse,hashlib,json,os,platform,sys,tempfile,subprocess,shutil,tarfile,urllib.request
from pathlib import Path
HERE=Path(__file__).resolve().parent
def fail(msg):raise SystemExit('ADTS install: '+msg)
def digest(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def checked(root):
    files={p.relative_to(root).as_posix():digest(p) for p in sorted(root.rglob('*')) if p.is_file() and not p.is_symlink()}
    return files
def manifest(path):
    return {k:h for h,k in (line.split('  ',1) for line in path.read_text().splitlines())}
def unpack(archive,wheels,hashes):
    if archive:
        with tarfile.open(archive,'r:gz') as t:
            for m in t:
                if m.name not in hashes or not m.isfile() or m.size>128*1024**2:fail('unexpected wheel archive entry')
                with (wheels/m.name).open('xb') as f:shutil.copyfileobj(t.extractfile(m),f)
    else:
        for name in hashes:
            pkg,ver=name.split('-')[:2]
            with urllib.request.urlopen(f'https://pypi.org/pypi/{pkg}/{ver}/json',timeout=60) as response:
                url=next(d['url'] for d in json.load(response)['urls'] if d['filename']==name)
            with urllib.request.urlopen(url,timeout=120) as response,(wheels/name).open('xb') as f:
                shutil.copyfileobj(response,f)
    if checked(wheels)!=hashes:fail('wheel set or SHA-256 mismatch')
def main():
    version=json.loads((HERE/'share/release.json').read_text())['version']
    p=argparse.ArgumentParser(description='Install to a new prefix. Default fetches locked wheels from PyPI.')
    p.add_argument('--prefix',type=Path,default=Path.home()/'.local/opt'/('adts-'+version))
    p.add_argument('--offline',metavar='DEPS.tar.gz',type=Path)
    p.add_argument('--uninstall',action='store_true')
    a=p.parse_args();prefix=a.prefix.expanduser().absolute()
    if prefix.is_symlink():fail('refusing a linked prefix')
    if a.uninstall:
        stamp=prefix/'.adts-install.json'
        if not stamp.is_file() or stamp.is_symlink():fail('no installation record')
        data=json.loads(stamp.read_text())
        if data.get('format')!='PD01' or data['version']!=version:fail('wrong version')
        actual=checked(prefix);actual.pop(stamp.name)
        if actual!=data['files'] or any(q.is_symlink() for q in prefix.rglob('*')):fail('foreign or modified files, no removal')
        for name in actual:(prefix/name).unlink()
        stamp.unlink()
        for q in sorted(prefix.rglob('*'),reverse=True):
            if q.is_dir() and q.relative_to(prefix).as_posix() in data['dirs']:
                try:q.rmdir()
                except OSError:pass
        try:prefix.rmdir()
        except OSError:pass
        print('Uninstalled',version);return
    if (sys.platform,platform.machine(),sys.version_info[:2],sys.implementation.name)!=('linux','x86_64',(3,12),'cpython'):fail('requires Linux x86_64 CPython 3.12')
    if prefix.exists() or HERE==prefix or HERE in prefix.parents:fail('use a new prefix outside the extracted package')
    hashes=manifest(HERE/'SHA256SUMS')
    for n,h in hashes.items():
        f=HERE/n
        if f.is_symlink() or not f.is_file() or digest(f)!=h:fail('package integrity '+n)
    prefix.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=prefix.parent,prefix='.pd01-') as t:
        stage=Path(t)/'stage';w=Path(t)/'wheels';w.mkdir()
        unpack(a.offline,w,manifest(HERE/'WHEELS.sha256'))
        for n in [*hashes,'SHA256SUMS']:
            target=stage/n;target.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(HERE/n,target)
        for n in ['bin/adts','install','slurm/npad.sbatch']:(stage/n).chmod(0o755)
        env=dict(os.environ,PIP_CONFIG_FILE=os.devnull,TMPDIR=t,ADTS_PYTHON=sys.executable)
        pip=next(w.glob('pip-*.whl'))
        subprocess.run([sys.executable,'-ISB','-c','import runpy,sys;sys.path.insert(0,sys.argv.pop(1));runpy.run_module("pip",run_name="__main__")',str(pip),'--isolated','install','--disable-pip-version-check','--no-index','--no-cache-dir','--no-compile','--no-deps','--no-warn-script-location','--target',str(stage/'lib/vendor'),'--find-links',str(w),'-r',str(stage/'requirements.txt')],env=env,check=True)
        # Generated console scripts contain absolute interpreter paths and are not used.
        if (stage/'lib/vendor/bin').is_dir():shutil.rmtree(stage/'lib/vendor/bin')
        subprocess.run([str(stage/'bin/adts'),'--check'],check=True,env=env)
        data=dict(format='PD01',version=version,files=checked(stage),dirs=[q.relative_to(stage).as_posix() for q in stage.rglob('*') if q.is_dir()])
        (stage/'.adts-install.json').write_text(json.dumps(data,sort_keys=True))
        if prefix.exists():fail('prefix became occupied')
        stage.rename(prefix)
    print('Installed',prefix/'bin/adts')
if __name__=='__main__':main()
