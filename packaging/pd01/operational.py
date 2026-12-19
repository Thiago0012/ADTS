"""Destructive tests are restricted to a new temporary installation and new test directory."""
import json,os,sys,subprocess,signal,time
from pathlib import Path
prefix=Path(sys.argv[1]).resolve()
area=Path(sys.argv[2]).resolve();area.mkdir();os.chdir(area)
adts=prefix/'bin/adts'
def run(tag,*args,code=0):
    with Path(tag+'.log').open('x') as f:
        r=subprocess.run([adts,*args],stdout=f,stderr=f)
    if code is not None:assert r.returncode==code,(tag,r.returncode)
    else:assert r.returncode!=0
    print(tag,'PASS',r.returncode,flush=True)
def launch(tag,*args):
    with Path(tag+'.log').open('x') as f:
        return subprocess.Popen([adts,*args],stdout=f,stderr=f)
def record(folder):return json.loads((Path(folder)/'result.json').read_text())
h=prefix/'examples/h2.inp';n=prefix/'examples/nh3.inp'
run('help','--help');run('integrity','--check')
p=launch('interrupt',n,'--out','stop','--level','restart')
deadline=time.monotonic()+160
while p.poll() is None:
    if len([k for k in Path('stop/native/checkpoint').glob('*.json') if not k.name.endswith('.scf.json')])>=2:
        p.send_signal(signal.SIGUSR1);break
    if time.monotonic()>deadline:
        p.terminate();raise TimeoutError()
    time.sleep(.003)
assert p.wait()==138,p.returncode
print('USR1 PASS',p.returncode,flush=True)
run('resume',n,'--resume-from','stop','--out','continued','--level','restart')
a=record('continued')
assert a['local'] and a['certificate']['index']==1
print('imported after USR1',len(json.load(open('continued/reused.json'))['keys']),flush=True)
run('replay',n,'--resume-from','continued','--out','again','--replay-only')
assert record('again')['certificate']==a['certificate']
run('foreign',h,'--resume-from','continued','--out','refuse','--replay-only',code=None)
x=launch('same1',h,'--level','debug')
y=launch('same2',h,'--level','restart')
assert x.wait()==y.wait()==0
folders=sorted(Path.cwd().glob('h2.adts*'))
assert len(folders)==2 and record(folders[0])['E']==record(folders[1])['E']
assert all((q/'native/checkpoint').is_dir() for q in folders)
print('concurrency PASS',flush=True)
run('occupied',h,'--out',folders[0],code=None)
assert record(folders[0])['E']==record(folders[1])['E']
key=next(k for k in (folders[0]/'native/checkpoint').glob('*.json') if not k.name.endswith('.scf.json'))
data=json.loads(key.read_text());data['E']=0;key.write_text(json.dumps(data))
run('corrupt',h,'--resume-from',folders[0],'--out','corrupt','--replay-only',code=None)
bad=Path('bad.inp');bad.write_text(h.read_text().replace('nprocs 1','nprocs 99999'))
run('affinity',bad,code=None)
run('opt',prefix/'examples/opt.inp','--out','minimum','--level','restart')
run('opt-resume',prefix/'examples/opt.inp','--out','minimum2','--resume-from','minimum')
assert record('minimum')['certificate']['E']==record('minimum2')['certificate']['E']
print('ALL PASS')
