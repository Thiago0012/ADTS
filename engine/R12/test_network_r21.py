"""Analytic diatomic double-well network and human/machine output regression."""
import bootstrap_r12
import json,tempfile,hashlib,re
from pathlib import Path
import numpy as np
from molecular_r21 import network
from branch_r21 import connectivity_audit
from report_r21 import Report

class Oracle:
 def __init__(self,rep):self.calls=0;self.pid='analytic-diatomic-double-well';self.memo={};self.report=rep;self.els=['H','H']
 def eg(self,x):
  x=np.asarray(x,float);k=x.tobytes()
  if k not in self.memo:
   r=np.linalg.norm(x[1]-x[0]);f=(r-1)**2*(r-2)**2;d=2*(r-1)*(r-2)*(2*r-3);g=np.zeros_like(x);g[1]=d*(x[1]-x[0])/r;g[0]=-g[1];self.memo[k]=float(f),g;self.calls+=1
  return self.memo[k]
 def event(self,*a,**kw):self.report.event(*a,**kw)
 def sample(self,*a):self.report.sample(*a)
 def network_update(self,r):self.report.network(r)

def main():
 with tempfile.TemporaryDirectory() as p:
  p=Path(p);rep=Report(p,'mock',['H','H']);o=Oracle(rep);a=np.array([[0.,0.,-.5],[0.,0.,.5]]);b=np.array([[0.,0.,-1.],[0.,0.,1.]])
  r=network(o,[('RC',a),('PC',b)],np.ones(2),p/'work',gtol=1e-5,mesh=7,candidates=3,relax=True,maxiter=30,connect=True)
  assert r['status']=='nuclear_network' and len(r['nodes'])==2 and len(r['edges'])==1
  ca=r['pairs'][0]['candidates'][0];audit=ca['connectivity_audit'];assert audit['accepted'] and abs(ca['classification']['E']-.0625)<1e-9
  bad=list(ca['branches']);bad[1]=bad[0];bad[3]=bad[2];assert not connectivity_audit(bad,np.array(ca['x']),np.ones(2))['accepted']
  rep.finalize(dict(status=r['status'],task='synthetic',seconds=1.25,new_evaluations=o.calls,n_nodes=len(r['nodes']),n_edges=len(r['edges'])));rep.close()
  report=(p/'mock.out').read_text();assert 'COMPUTATIONAL TIME' in report and not re.search(r'^\s*\[\s*\d+\.\d+ s\]',report,re.M);assert max(map(len,report.splitlines()))<=100
  man=json.loads((p/'mock.results/manifest.json').read_text());assert all(hashlib.sha256((p/'mock.results'/a['path']).read_bytes()).hexdigest()==a['sha256'] for a in man['files'])
  print(json.dumps(dict(status=r['status'],nodes=len(r['nodes']),edges=len(r['edges']),evaluations=o.calls,TS_energy=ca['classification']['E'],audit=audit,manifest_files=len(man['files']),max_output_width=max(map(len,report.splitlines()))),indent=2))
if __name__=='__main__':main()
