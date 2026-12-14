"""Reproducible mathematical tests, no external quantum engine."""
import bootstrap_r12
import json,numpy as np
from molecular_math_r21 import local,curvature_model,molecular
from vibrations_r21 import certificate,classify
from surrogate_r21 import LocalGP,cov
from pes_r12 import refine
class Counter:
 def __init__(self,f):self.f=f;self.memo={};self.calls=0
 def eg(self,x):
  x=np.asarray(x,float);key=x.tobytes()
  if key not in self.memo:self.memo[key]=self.f(x);self.calls+=1
  return self.memo[key]
def double(x):
 a,b=x;return (a*a-1)**2+.7*(b-.25*a*a)**2,np.array([4*a*(a*a-1)-.7*a*(b-.25*a*a),1.4*(b-.25*a*a)])
def muller(x):
 A=np.array([-200,-100,-170,15]);a=np.array([-1,-1,-6.5,.7]);b=np.array([0,0,11,.6]);c=np.array([-10,-10,-6.5,.7]);X=np.array([1,0,-.5,-1]);Y=np.array([0,.5,1.5,1]);u=x[0]-X;v=x[1]-Y;f=A*np.exp(a*u*u+b*u*v+c*v*v)/100
 return float(sum(f)),np.array([sum(f*(2*a*u+b*v)),sum(f*(b*u+2*c*v))])
def test():
 results={}
 for name,f,x,root in [('double',double,np.array([.25,.30]),[0.,0.]),('muller1',muller,np.array([-.7,.65]),[-.8220016,.6243128]),('muller2',muller,np.array([.20,.10]),[.2124866,.2929883]),('muller_distant',muller,np.array([.30,.0]),[.2124866,.2929883])]:
  entry={}
  for gp in (False,True):
   o=Counter(f);r=local(o.eg,x,'index1',tangent=np.array([1.,0.]),maxiter=100,gtol=1e-7,surrogate=gp);before=o.calls;c,v=certificate(o.eg,np.array(r['x']),1e-6,h=.0005);entry[str(gp)]=dict(result=r,certification=c,search_evaluations=before,total_evaluations=o.calls,root_error=float(np.linalg.norm(np.array(r['x'])-root)))
  o=Counter(f);r=refine(o.eg,x,np.array([1.,0.]),gtol=1e-7,maxiter=100);entry['legacy']=dict(result=r,total_evaluations=o.calls)
  results[name]=entry
 rng=np.random.default_rng(21);U=np.linalg.qr(rng.normal(size=(24,24)))[0];H=(U*np.r_[-.5,np.geomspace(.08,3,23)])@U.T
 f=lambda x:(float(.5*x@H@x),H@x);o=Counter(f);start=rng.normal(size=24)*.03;r=local(o.eg,start,'index1',tangent=U[:,0],maxiter=100,gtol=1e-7,max_modes=0);n=o.calls;c,_=certificate(o.eg,np.array(r['x']),1e-6);results['quadratic24']=dict(result=r,certification=c,search_evaluations=n,total_evaluations=o.calls);o2=Counter(f);r2=refine(o2.eg,start,U[:,0],gtol=1e-7,maxiter=100);results['quadratic24']['legacy']=dict(result=r2,total_evaluations=o2.calls)
 o=Counter(double);r=local(o.eg,[.8,.4],'minimum',gtol=1e-8,maxiter=100);c,_=certificate(o.eg,np.array(r['x']),1e-6);results['minimum']=dict(result=r,certification=c,calls=o.calls)
 o=Counter(double);c,_=certificate(o.eg,np.array([.7,.7]),1e-6);assert o.calls==1 and c['index'] is None;results['gate']=dict(calls=o.calls,classification=c)
 obs=[(np.array(q),*double(np.array(q))) for q in [[.1,.2],[.3,.1],[-.1,.1]]];x,e,g=obs[0];gp=LocalGP(obs,x,e,g,np.eye(2),.4);q=np.array([.16,.14]);E,gg,sg=gp.predict(q);fd=np.array([(gp.predict(q+h)[0]-gp.predict(q-h)[0])/2e-5 for h in np.eye(2)*1e-5]);assert np.max(abs(fd-gg))<1e-7;results['gp']=dict(fd_error=float(np.max(abs(fd-gg))),posterior_sigma=sg.tolist())
 for name in ('double','muller1','muller2'):
  for method in ('False','True'):
   q=results[name][method];assert q['certification']['kind']=='index1' and q['root_error']<1e-5,(name,method)
 assert results['quadratic24']['certification']['kind']=='index1' and np.linalg.norm(results['quadratic24']['result']['x'])<1e-5
 assert results['minimum']['certification']['kind']=='minimum'
 c,_=certificate(lambda x:(-float(x@x),-2*x),np.zeros(2),1e-6);assert c['kind']=='higher_index' and c['index']==2;results['higher_index']=c
 return results
if __name__=='__main__':
 r=test();print(json.dumps(r,indent=2,allow_nan=False))
