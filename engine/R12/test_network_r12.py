import bootstrap_r12
import numpy as np,json,tempfile,shutil
from pathlib import Path
from molecular_r12 import network
from report_r12 import Report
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
root=Path(__file__).resolve().parent;dest=root/'validated_examples'/'synthetic_network';dest.mkdir(parents=True,exist_ok=True)
with tempfile.TemporaryDirectory() as td:
 p=Path(td);rep=Report(p,'synthetic',['H','H','H']);rep.line('SYNTHETIC ANALYTICAL PES; NO ELECTRONIC CALCULATION');o=Model(rep);st=[(f'M{i}',np.array([[0.,0.,0.],[r,0.,0.],[0.,1.8,0.]])) for i,r in enumerate((1.3,1.9,2.5))];r=network(o,st,np.ones(3),p/'work',mesh=9,candidates=3,maxiter=40);rep.close();assert len(r['nodes'])==3 and len(r['edges'])==2;assert r['rankings'];assert (p/'synthetic.edges.tsv').exists();assert len(list((p/'synthetic_caminhos').glob('TS_*.xyz')))==2
 rec=dict(status=r['status'],nodes=len(r['nodes']),edges=len(r['edges']),evaluations=o.calls,trace_xyz=len(list((p/'synthetic_caminhos').glob('*trj.xyz'))),hessian_files=len(list((p/'synthetic_caminhos').glob('*.hess'))));print(rec,flush=True);(root/'network_tests.json').write_text(json.dumps(rec,indent=2));
 for q in p.iterdir():
  if q.name!='work':shutil.copytree(q,dest/q.name,dirs_exist_ok=True) if q.is_dir() else shutil.copyfile(q,dest/q.name)
