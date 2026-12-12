"""Synthetic graph integration and export consistency. No electronic benchmark claim."""
import bootstrap_r12
import json,csv,tempfile,shutil,hashlib
from pathlib import Path
import numpy as np
from molecular_r12 import network
from report_r14 import Report, diagnostic
class Model:
 def __init__(self,rep):self.els=['H','H','H'];self.pid='synthetic_invariant_triatomic_v1';self.calls=0;self.memo={};self.report=rep
 def event(self,*a,**kw):self.report.event(*a,**kw)
 def network_update(self,r):self.report.network(r)
 def sample(self,*a):self.report.sample(*a)
 def optimization_cycle(self,*a):self.report.opt(*a)
 def eg(self,x):
  k=np.asarray(x).tobytes()
  if k in self.memo:return self.memo[k]
  self.calls+=1;a=x[1]-x[0];b=x[2]-x[0];r=np.linalg.norm(a);s=np.linalg.norm(b);u=a/r;v=b/s;c=u@v;roots=np.array([1.3,1.9,2.5]);z=r-roots;f=np.prod(z);df=z[0]*z[1]+z[0]*z[2]+z[1]*z[2];E=8*f*f+.2*(s-1.8)**2+.2*c*c;ga=16*f*df*u+.4*c*(v-c*u)/r;gb=.4*(s-1.8)*v+.4*c*(u-c*v)/s;self.memo[k]=E,np.array([-ga-gb,ga,gb]);return self.memo[k]
def xyz_frames(p):
 lines=p.read_text().splitlines();i=0;count=0
 while i<len(lines):
  n=int(lines[i]);assert n==3 and len(lines[i+2:i+2+n])==n;assert all(row.split()[0]=='H' for row in lines[i+2:i+2+n]);i+=n+2;count+=1
 return count
with tempfile.TemporaryDirectory() as td:
 p=Path(td);rep=Report(p,'synthetic',['H','H','H']);rep.line('SYNTHETIC ANALYTICAL PES; NO ELECTRONIC CALCULATION');o=Model(rep);st=[(f'M{i}',np.array([[0.,0.,0.],[r,0.,0.],[0.,1.8,0.]])) for i,r in enumerate((1.3,1.9,2.5))];r=network(o,st,np.ones(3),p/'work',mesh=9,candidates=3,maxiter=40);rep.finalize({'status':r['status']});rep.close();assert len(r['nodes'])==3 and len(r['edges'])==2;assert r['rankings'];base=p/'synthetic.results';paths=list((base/'mechanisms').glob('PATH_*'));assert len(paths)==3
 for d in paths:
  route=json.loads((d/'path.json').read_text());rows=list(csv.DictReader((d/'profile.csv').open()));assert len(rows)==xyz_frames(d/'stationary_points.xyz')==2*len(route['route']['edges'])+1;assert float(rows[0]['relative_E_kcal_mol'])==0;assert all((d/f).is_file() for seg in route['segments'] for f in seg['branch_files']);assert all(len(seg['branch_files'])==4 for seg in route['segments'])
 man=json.loads((base/'manifest.json').read_text());assert all(hashlib.sha256((base/f['path']).read_bytes()).hexdigest()==f['sha256'] for f in man['files']);ev=[json.loads(l) for l in (p/'synthetic.logs/events.jsonl').read_text().splitlines()];assert any(e['event']=='NUCLEAR_CLASSIFICATION' for e in ev);assert diagnostic('SCF failed')[0]=='ADTS-SCF-001';assert diagnostic('Insufficient scratch space')[0]=='ADTS-RES-002'
 dest=Path(__file__).resolve().parents[1]/'R14_validation'/'synthetic';dest.mkdir(exist_ok=True)
 for q in p.iterdir():
  if q.name!='work':shutil.copytree(q,dest/q.name,dirs_exist_ok=True) if q.is_dir() else shutil.copy2(q,dest/q.name)
 print(json.dumps(dict(status='PASS',nodes=len(r['nodes']),edges=len(r['edges']),paths=len(paths),events=len(ev),manifest_files=len(man['files'])),indent=2))
