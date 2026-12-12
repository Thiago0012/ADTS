import bootstrap
import json,time
import numpy as np
from chol_adjoint_r9 import reverse,fixed
from gradient_r9 import gradient
from engine_r9 import scf
from resources_r7 import Resources
rng=np.random.default_rng(21);B=rng.normal(size=(12,12));A=B@B.T+np.eye(12);C=rng.normal(size=(12,12));C=(C+C.T)/2;p=[3,7,2,5];L=fixed(A,p);G=rng.normal(size=L.shape);U=reverse(L,p,G);ref=np.sum(U*C[:,p].T);fd=(np.sum(fixed(A+1e-5*C,p)*G)-np.sum(fixed(A-1e-5*C,p)*G))/2e-5
out={'adjoint':dict(analytic=ref,fd=fd,error=abs(ref-fd))};print(out,flush=True)
res=Resources(1200,'scratch',128)
for name,els,x,c,m,b,met,eps in [('H2',['H','H'],[[0,0,0],[0,0,1.5]],0,1,'sto-3g','pbe0',None),('water',['O','H','H'],[[0,0,0],[1.43,0,1.1],[-1.43,0,1.1]],0,1,'sto-3g','pbe0',78.4),('OHminus',['O','H'],[[0,0,0],[0,0,1.85]],-1,1,'sto-3g','pbe0',78.4),('H2polar',['H','H'],[[0,0,0],[0,0,1.5]],0,1,'6-31g(d,p)-6d','pbe0',None)]:
 t=time.monotonic();x=np.array(x,float);kw=dict(grid=(18,8,16),res=res,dielectric=eps,surface_n=50,chol_tol=1e-9);print('BEGIN',name,flush=True)
 try:
  r,g=gradient(els,x,c,m,b,met,**kw);v=rng.normal(size=x.shape);v/=np.linalg.norm(v);fd=[];piv=[]
  for h in (.001,.0005):
   a=scf(els,x+h*v,c,m,b,met,**kw);bb=scf(els,x-h*v,c,m,b,met,**kw);fd.append((a['E']-bb['E'])/(2*h));piv.append([a['eri_meta']['pivots']==r['eri_meta']['pivots'],bb['eri_meta']['pivots']==r['eri_meta']['pivots']])
  out[name]=dict(E=r['E'],analytic=float(np.sum(g*v)),fd=fd,error=abs(fd[-1]-np.sum(g*v)),force_sum=float(np.linalg.norm(g.sum(0))),rank=r['eri_meta']['rank'],pivots_same=piv,seconds=time.monotonic()-t)
 except Exception as e:out[name]={'error_message':repr(e)};import traceback;traceback.print_exc()
 print(name,out[name],flush=True);open('gradient_tests.json','w').write(json.dumps(out,indent=2))
