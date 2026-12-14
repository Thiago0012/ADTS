"""R22 regression and verification tests; no external electronic engine."""
import bootstrap_r12
import json,numpy as np
from pathlib import Path
from internals_r22 import internal_rows,metric,PairDescriptor
from search_r9 import chart
from test_math_r21 import Counter,double,muller
from molecular_math_r22 import local,molecular
from vibrations_r22 import certificate,classify
from surrogate_r22 import GP,cov,proposal
from graph_r22 import rank_graph
from scipy.spatial.transform import Rotation

def main():
 out={};rng=np.random.default_rng(42)
 x=np.array([[0.,0.,0.],[1.7,.15,0.],[2.7,1.1,.2],[3.2,1.4,1.5]])
 els=['C']*4;m=np.full(4,12.);Q,_,_=chart(x,m);B,w,k,v=internal_rows(x,Q,els,True);z=rng.normal(size=Q.shape[1]);z/=np.linalg.norm(z);dr=(Q@z).reshape(x.shape)*1e-5
 vp=internal_rows(x+dr,Q,els,True)[3];vm=internal_rows(x-dr,Q,els,True)[3];err=float(np.max(abs((vp-vm)/2e-5-B@z)));assert err<1e-8
 H,diag=metric(x,Q,els);R=Rotation.from_rotvec([.5,-.2,.9]).as_matrix();T=np.kron(np.eye(len(x)),R);Hr,_=metric(x@R.T+np.array([2.,-3.,1.]),T@Q,els);rot=float(np.max(abs(Hr-H)));assert rot<1e-12
 out['internal_metric']=dict(derivative_error=err,rotation_error=rot,**diag)
 xl=np.array([[0.,0.,-2.],[0.,0.,0.],[0.,0.,2.]]);Ql,*_=chart(xl,np.ones(3));Hl,dl=metric(xl,Ql,['O','Si','O']);assert np.linalg.eigvalsh(Hl)[0]>.059999;out['linear']=dl
 # descriptor and derivative GP, test training on a distorted molecule and true gradient consistency
 desc=PairDescriptor(x,Q);des2=PairDescriptor(x@R.T+np.array([2.,-3.,1.]),T@Q);q=rng.normal(size=Q.shape[1])*.08;v0,J=desc(q);v2,J2=des2(q);derr=float(max(np.max(abs(v0-v2)),np.max(abs(J-J2))));assert derr<1e-12
 fd=np.column_stack([(desc(q+h)[0]-desc(q-h)[0])/2e-5 for h in np.eye(len(q))*1e-5]);assert np.max(abs(fd-J))<1e-8
 f=lambda q:(float(.5*q@q+.1*np.sum(q**3)),q+.3*q*q);obs=[(u,*f(u)) for u in [np.zeros(len(q)),q,-q,q*.5]];gp=GP(obs,np.zeros(len(q)),0.,np.zeros(len(q)),np.eye(len(q)),desc,.2);u=q*.25;e,g,sg=gp.predict(u);gfd=np.array([(gp.predict(u+h)[0]-gp.predict(u-h)[0])/2e-5 for h in np.eye(len(u))*1e-5]);assert np.max(abs(gfd-g))<1e-7
 out['descriptor_gp']=dict(invariance=derr,jacobian_fd=float(np.max(abs(fd-J))),energy_gradient_fd=float(np.max(abs(gfd-g))),cov_symmetry=float(np.max(abs(cov(q,u,.2,1.,desc)-cov(u,q,.2,1.,desc).T))))
 # known surfaces with both policies; only fully certified points count
 from molecular_math_r21 import local as oldlocal
 from vibrations_r21 import certificate as oldcert
 out['saddles']={}
 for name,f,x0,target in [('double',double,[.25,.30],[0.,0.]),('muller1',muller,[-.7,.65],[-.8220016,.6243128]),('muller2',muller,[.20,.10],[.2124866,.2929883]),('muller_distant',muller,[.30,0.],None)]:
  row={}
  for label,fun,cf,gpflag in [('R21',oldlocal,oldcert,False),('R22',local,certificate,False),('R22_GP',local,certificate,True)]:
   o=Counter(f);r=fun(o.eg,np.array(x0),'index1',tangent=np.array([1.,0.]),gtol=1e-7,maxiter=100,surrogate=gpflag);before=o.calls;c,_=cf(o.eg,np.array(r['x']),1e-6,h=.0005);row[label]=dict(search_calls=before,total_calls=o.calls,kind=c['kind'],root=r['x'],root_error=None if target is None else float(np.linalg.norm(np.asarray(r['x'])-target)),gp_proposals=sum(v['surrogate_used'] for v in r['history']),gp_failure_count=r.get('surrogate_failure_count',0))
   if target is not None:assert c['kind']=='index1' and row[label]['root_error']<1e-5,(name,label,row[label])
  out['saddles'][name]=row
 # Early negative subspace rejection. Counter records actual evaluations.
 d=24;A=np.diag(np.r_[-2.,-1.,np.linspace(.1,2,d-2)]);o=Counter(lambda x:(float(.5*x@A@x),A@x));c,_=certificate(o.eg,np.zeros(d),expected='index1');assert c['kind']=='unconfirmed' and c['index'] is None and c['certification']=='preliminary_wrong_index';n=o.calls
 full,_=certificate(o.eg,np.zeros(d),force=True);assert full['kind']=='higher_index' and full['index']==2
 out['early_rejection']=dict(dimension=d,preliminary_calls=n,full_nominal_calls=4*d+1,classification=c['certification'],confirmed_full_index=full['index'])
 A=np.diag(np.r_[-1.,np.linspace(.1,2,d-1)]);o=Counter(lambda x:(float(.5*x@A@x),A@x));c,_=certificate(o.eg,np.zeros(d),expected='index1');assert c['kind']=='index1' and o.calls==4*d+1;out['full_certification']=dict(calls=o.calls,index=c['index'])
 # Rechart across a large distortion of a diatomic, exact certificate reuse.
 class Bond(Counter):
  els=['H','H'];pid='bond-analytic'
 def bond(x):
  v=x[1]-x[0];r=np.linalg.norm(v);g=(r-4.)*v/r;return .5*(r-4.)**2,np.array([-g,g])
 o=Bond(bond);y,r,_=molecular(o,np.array([[0.,0.,-.6],[0.,0.,.6]]),np.ones(2),'minimum',maxiter=60);assert r['success'] and len(r['charts'])>1;before=o.calls;c,_=classify(o,y,np.ones(2));assert c.get('certificate_reused_exact') and o.calls==before;out['rechart']=dict(charts=len(r['charts']),transported=sum(t['transported_model'] for t in r['charts']),gradient_norm=r['classification']['gradient_norm'],calls=o.calls,exact_certificate_reused=True)
 # Check exact minimax survives enumeration truncation and preserves parallel edges.
 nodes=[dict(E=0.) for _ in range(4)];edges=[dict(ends=[0,1],E=4.),dict(ends=[1,3],E=4.),dict(ends=[0,2],E=2.),dict(ends=[2,3],E=3.),dict(ends=[0,2],E=1.)];r=rank_graph(nodes,edges,0,3,max_paths=1);assert r['truncated'] and r['lowest']['max_TS_E']==3.;out['minimax']=r
 # Two distinct saddles between the same two minima on an analytic 2D PES.
 from scipy.integrate import solve_ivp
 def ring(q):
  a,b=q;s=a*a+b*b-1;return float(s*s+b*b),np.array([4*a*s,4*b*s+2*b])
 links=[]
 for y0 in (.8,-.8):
  o=Counter(ring);r=local(o.eg,np.array([.08,y0]),'index1',gtol=1e-8,maxiter=70,tangent=np.array([1.,0.]));q=np.array(r['x']);c,v=certificate(o.eg,q,gtol=1e-7,h=.0005);assert c['kind']=='index1';ends=[]
  for sign in (-1,1):
   sol=solve_ivp(lambda t,z:-ring(z)[1],(0,20),q+sign*.01*v,rtol=1e-9,atol=1e-10);assert sol.success;end=sol.y[:,-1];assert np.linalg.norm(ring(end)[1])<1e-7;ends.append(end.tolist())
  assert np.sign(ends[0][0])!=np.sign(ends[1][0]);links.append(dict(saddle=q.tolist(),energy=c['E'],endpoints=ends))
 assert np.sign(links[0]['saddle'][1])!=np.sign(links[1]['saddle'][1]);out['alternative_channels']=links
 print(json.dumps(out,indent=2,allow_nan=False,default=lambda x:x.item()))
if __name__=='__main__':main()
