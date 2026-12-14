"""Analytic three-minimum network, multiple saddles and disconnected controls."""
import bootstrap_r12
import json,tempfile,hashlib,re
from pathlib import Path
import numpy as np
from molecular_r22 import network
from branch_r22 import connectivity_audit,trace
from vibrations_r22 import classify
from report_r22 import Report
from graph_r22 import rank_graph
from identity_r22 import identity
from test_network_r21 import Oracle as Base

class Oracle(Base):
 def __init__(self,rep):super().__init__(rep);self.pid='analytic-triple-well'
 def eg(self,x):
  x=np.asarray(x,float);key=x.tobytes()
  if key not in self.memo:
   v=x[1]-x[0];r=np.linalg.norm(v);t=r-2;f=.2*(t**3-t)**2;d=.4*(t**3-t)*(3*t*t-1);g=d*v/r;self.memo[key]=float(f),np.array([-g,g]);self.calls+=1
  return self.memo[key]

def main():
 with tempfile.TemporaryDirectory() as p:
  p=Path(p);rep=Report(p,'triple',['H','H']);o=Oracle(rep);a=lambda r:np.array([[0.,0.,-r/2],[0.,0.,r/2]])
  # Explicit endpoints and middle well; not an autonomous mechanism discovery benchmark.
  r=network(o,[('RC',a(1.)),('INT',a(2.)),('PC',a(3.))],np.ones(2),p/'work',gtol=1e-5,mesh=11,candidates=4,relax=True,maxiter=40,connect=True,math_options=dict(branch_maxiter=200))
  assert r['status']=='nuclear_network' and len(r['nodes'])==3 and len(r['edges'])==2,(len(r['nodes']),len(r['edges']))
  ids=[e['node'] for e in r['endpoints']];rg=rank_graph(r['nodes'],r['edges'],ids[0],ids[2]);assert len(rg['lowest']['edges'])==2 and abs(rg['lowest']['max_TS_E']-.2*4/27)<1e-8
  assert all(abs(ed['E']-.2*4/27)<1e-8 for ed in r['edges'])
  assert rank_graph(r['nodes'],r['edges'][:1],ids[0],ids[2])['lowest'] is None
  assert identity(a(1),{'E':0},a(1.05),{'E':0})['state']=='ambiguous'
  assert identity(a(1),{'E':0},a(2),{'E':0})['state']=='distinct'
  assert identity(a(1),{'E':0},a(1.00001),{'E':0})['state']=='same'
  ts=np.asarray(r['edges'][0]['x']);cc,mode=classify(o,ts,np.ones(2));br=trace(o,ts,cc,mode,np.ones(2),1,.18,1e-5,200,.12);assert br['status']=='minimum_recovered';before=o.calls;again=trace(o,ts,cc,mode,np.ones(2),1,.18,1e-5,200,.12);assert again.get('trajectory_reused_exact') and o.calls==before
  # Changing discretization must not use that exact cache entry.
  other=trace(o,ts,cc,mode,np.ones(2),1,.035,1e-5,200,.06);assert not other.get('trajectory_reused_exact',False)
  audits=[v['connectivity_audit'] for pair in r['pairs'] for v in pair['candidates'] if v.get('verified')];assert len(audits)>=2
  rep.finalize(dict(status=r['status'],task='synthetic',seconds=1.25,new_evaluations=o.calls,n_nodes=len(r['nodes']),n_edges=len(r['edges'])));rep.close()
  report=(p/'triple.out').read_text();assert 'COMPUTATIONAL TIME' in report and not re.search(r'^\s*\[\s*\d+\.\d+ s\]',report,re.M);assert max(map(len,report.splitlines()))<=100
  man=json.loads((p/'triple.results/manifest.json').read_text());assert all(hashlib.sha256((p/'triple.results'/a['path']).read_bytes()).hexdigest()==a['sha256'] for a in man['files'])
  print(json.dumps(dict(status=r['status'],nodes=len(r['nodes']),edges=len(r['edges']),evaluations=o.calls,exact_trajectory_reuse=True,ambiguous_identity_rejected=True,minimum_distances=[float(np.linalg.norm(np.asarray(n['x'])[1]-np.asarray(n['x'])[0])) for n in r['nodes']],saddle_distances=[float(np.linalg.norm(np.asarray(n['x'])[1]-np.asarray(n['x'])[0])) for n in r['edges']],saddle_energies=[e['E'] for e in r['edges']],route=rg['lowest'],verified_audits=audits,manifest_files=len(man['files']),max_output_width=max(map(len,report.splitlines()))),indent=2,default=lambda x:x.item()))
if __name__=='__main__':main()
