"""Collect only completed jobs. Preserve failed or partial branches verbatim."""
from pathlib import Path
import os,time,json,shutil,subprocess,sys
lab=Path(os.environ['LAB'])
raw=lab/'raw'
out=lab/'tables'
def send(*files):
    if not (lab/"send").is_file():return  # Local reproduction without Relay.
    subprocess.run(['bash',str(lab/'send'),*files],check=True)
def record(name):
    p=raw/name
    a=json.loads((p/'result.json').read_text())
    event=out/f'{name}.event.msg'
    info=dict(case=name,decision=a['status'],local=a['local'],connected=a['connected'],seconds=a.get('seconds'),peak_KiB=a.get('peak_KiB'))
    if 'accounting' in a:info.update(Eg=a['accounting']['attempted_new_Eg'])
    if a.get('certificate'):
        c=a['certificate']
        info.update(E_Eh=c.get('E'),gradient_Eh_bohr=c.get('gradient_norm'),freq_cm1=c.get('frequencies_cm1'))
    s=subprocess.run([sys.executable,str(Path(__file__).with_name('audit.py')),name],capture_output=True,text=True)
    (lab/(name+'.audit.log')).write_text(s.stdout+s.stderr)
    info.update(record_audit=s.returncode==0)
    event.write_text(json.dumps(info,ensure_ascii=False))
    send(event)
    if not s.returncode:send(*sorted(out.glob('IM01W_'+name+'_*.json')),*sorted(out.glob('IM01W_'+name+'_*.csv')))
    for n in ('freq_cm-1.txt','stationary_check.xyz','H_mw.txt','result.json'):
        if not (p/n).exists():continue
        file=out/('IM01W_'+name+'_'+n)
        shutil.copyfile(p/n,file);send(file)
    print(info,flush=True)
if __name__=='__main__':
    names=set(sys.argv[1:])
    while names:
        for n in sorted(names):
            p=raw/n/'result.json'
            if p.exists() and time.time()-p.stat().st_mtime>5:
                record(n)
                names.remove(n)
        if names:time.sleep(15)
