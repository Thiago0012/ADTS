"""Native executable regression, real HF calculations, no external oracle."""
import json, pathlib, subprocess, tempfile, shutil, hashlib, os
ROOT=pathlib.Path(__file__).resolve().parents[1]
DEST=ROOT/'R12'/'validation_r13'; DEST.mkdir(exist_ok=True)
results={}
def save(): (DEST/'native_tests.json').write_text(json.dumps(results,indent=2))
def run(f,*args,expected=0):
 r=subprocess.run([str(ROOT/'adts'),str(f),*args],capture_output=True,text=True,timeout=240)
 print(f.name,args,r.returncode,r.stdout[-300:],r.stderr[-400:],flush=True)
 assert r.returncode==expected,(r.returncode,r.stdout,r.stderr)
 return r
with tempfile.TemporaryDirectory() as tmp:
 w=pathlib.Path(tmp)
 template='! HF STO-3G {task}\n%resources\n memory_mib 700\n threads 2\n budget 100\nend\n* xyz 0 1\nH 0 0 0\nH 0 0 {r}\n*\n'
 for task in ['SP','ENGRAD','OPT','FREQ']:
  f=w/(task+'.inp'); f.write_text(template.format(task=task,r=.78 if task=='OPT' else .712 if task=='FREQ' else .74))
  if task=='FREQ':
   # Use optimized geometry from preceding job, in angstrom, to test equilibrium vibrations.
   geo=(w/'OPT.final.xyz').read_text().splitlines()[2:]; f.write_text('! HF STO-3G FREQ\n%resources\n memory_mib 700\n threads 2\n budget 100\nend\n* xyz 0 1\n'+'\n'.join(geo)+'\n*\n')
  sha=hashlib.sha256(f.read_bytes()).hexdigest();run(f);j=json.loads(f.with_suffix('.json').read_text());assert 'ADTS TERMINATED NORMALLY' in f.with_suffix('.out').read_text();assert hashlib.sha256(f.read_bytes()).hexdigest()==sha
  results[task]={'status':j['status'],'energy_Eh':j['E'],'new_evaluations':j['new_evaluations'],'seconds':j['seconds'],'peak_RSS_MiB':j['peak_RSS_MiB']}
  if task in ('FREQ','OPT'):
   c=j['classification'] if task=='FREQ' else j['optimization']['classification'];results[task]['frequencies_cm1']=c['frequencies_cm1'];assert c['kind']=='minimum' and len(c['frequencies_cm1'])==1 and c['frequencies_cm1'][0]>0
  if task in ('SP','ENGRAD'):
   run(f,'--resume');k=json.loads(f.with_suffix('.json').read_text());assert k['new_evaluations']==0 and k['reused']==1;results[task]['resume_reused']=k['reused']
  for p in w.glob(task+'.*'):
   if p.is_file():shutil.copy2(p,DEST/p.name)
  save()
 f=w/'SP.inp';run(f,expected=2);old=f.read_text();f.write_text(old.replace('0.74','0.75'));run(f,'--resume',expected=2);f.write_text(old)
 f=w/'collision.inp';f.write_text(template.format(task='SP',r=.74));g=w/'collision.final.xyz';g.write_text('PROTECTED');run(f,expected=2);assert g.read_text()=='PROTECTED'
 g.unlink();g.symlink_to(w/'SP.inp');run(f,expected=2);assert g.is_symlink()
 f=w/'bad.inp';f.write_text(template.format(task='SP',r=.74).replace('xyz 0 1','xyz 0 2'));run(f,expected=2);assert not f.with_suffix('.out').exists()
 f=w/'lock.inp';f.write_text(template.format(task='SP',r=.74));import fcntl
 lock=w/'.adts_work'/'lock'/'RUN.lock';lock.parent.mkdir(parents=True);fd=lock.open('w');fcntl.flock(fd,fcntl.LOCK_EX|fcntl.LOCK_NB);run(f,expected=2);fd.close()
 results['guards']={'overwrite':'PASS','changed_input_resume':'PASS','existing_output':'PASS','symlink':'PASS','charge_multiplicity':'PASS','concurrent_lock':'PASS'};save()
print('PASS native R13',flush=True)
