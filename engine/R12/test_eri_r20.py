import bootstrap_r12
import numpy as np, tempfile,time,json
from numba import set_num_threads
from threadpoolctl import threadpool_limits
from resources_r7 import Resources
from basis_r7 import basis,Z
from eri_kernel_r19 import records,two_body,primitive
from eri_control_r20 import pair_bounds,evaluate
from gradient_r19 import gradient as old_gradient
from gradient_r20 import gradient
from packed_eri_r20 import decompose
from adjoint_r20 import condition

def log(**x):print(json.dumps(x),flush=True)
def maxerr(a,b):return float(np.max(abs(a-b)))
set_num_threads(4)
with tempfile.TemporaryDirectory() as td,threadpool_limits(limits=1):
 r=Resources(1200,td,128);els=['Si','O'];x=np.array([[0.,0.,0.],[.2,.1,3.1]]);b=basis(tuple(els),'6-31+g(d,p)-6d');ii,jj=np.tril_indices(len(b[0]));ij=np.column_stack((ii,jj));rec=records(x,b,ij,r);B,D=pair_bounds(*rec);rng=np.random.default_rng(20);piv=np.array([0,7,len(ij)//2,len(ij)-1]);U=rng.normal(size=(len(piv),len(ij)))*1e-5;U[:,::2]*=1e-10
 g0=two_body(len(x),b[0],ij,piv,U,*rec).sum(0);g,s=evaluate(len(x),b[0],ij,piv,U,rec);log(test='partition',error=maxerr(g,g0),**s);assert maxerr(g,g0)<1e-12
 for budget in (1e-9,1e-7,1e-5):
  gg,s=evaluate(len(x),b[0],ij,piv,U,rec,(B,D),budget);err=maxerr(gg,g0);log(test='screen',budget=budget,error=err,**s);assert err<=s['bound']+1e-13 and s['bound']<=budget
 off,p,cent,deg,c,w=rec
 for _ in range(200):
  k,l=rng.integers(0,len(ij),2);v=np.zeros((3,3))
  for a in range(off[k],off[k+1]):
   for bb in range(off[l],off[l+1]):
    _,gg=primitive(p[a],cent[a],deg[k],c[a],p[bb],cent[bb],deg[l],c[bb],True);v+=w[a]*w[bb]*gg
  bounds=np.vstack((D[k,0]*B[l],D[k,1]*B[l],D[l,0]*B[k]));assert np.all(abs(v)<=bounds+1e-13)
 log(test='quartet_bounds',samples=200,status='PASS')
 els=['O','H'];x=np.array([[0.,0.,0.],[.2,.1,1.83]]);kw=dict(charge=-1,method='pbe0',name='6-31+g(d,p)-6d',res=r,chol_tol=1e-9,grid=(30,12,24),dielectric=78.4,surface_n=50)
 a,g0=old_gradient(els,x,**kw);c,g=gradient(els,x,**kw);log(test='integrated_reverse',energy_error=abs(a['E']-c['E']),gradient_error=maxerr(g,g0),control=c['eri_gradient_control']);assert abs(a['E']-c['E'])<1e-9 and maxerr(g,g0)<1e-8
 c,g=gradient(els,x,**kw,adjoint_mode='inner',derivative_budget=1e-8);err=maxerr(g,g0);log(test='integrated_screened',energy_error=abs(a['E']-c['E']),gradient_error=err,control=c['eri_gradient_control']);assert err<1e-8+1e-10
 b=basis(tuple(els),kw['name']);z=np.array([Z[e] for e in els],float);_,_,f,m=decompose(x,z,b,r,1e-11);piv=m['pivots'];rc=condition(f.blocks,piv);f.close();log(test='anchor',rank=len(piv),rcond=rc)
 h=1e-3;v=np.array([[0.,0.,-.5],[0.,0.,.5]]);v/=np.linalg.norm(v);glist=[];elist=[];md=[]
 for step in (0.,h,-h,h/2,-h/2):
  a,g=gradient(els,x+step*v,**kw,fixed_pivots=piv,adjoint_mode='inner');assert a['eri_meta']['pivots']==piv;glist.append(g);elist.append(a['E']);md.append(a['eri_meta']['max_residual'])
 fd=(elist[1]-elist[2])/(2*h);fd2=(elist[3]-elist[4])/h;hv=(glist[1]-glist[2])/(2*h);hv2=(glist[3]-glist[4])/h;log(test='fixed_stencil',rank=len(piv),max_residual=max(md),fd_error=abs(fd-np.sum(glist[0]*v)),fd_half_error=abs(fd2-np.sum(glist[0]*v)),hv_difference=maxerr(hv,hv2));assert max(md)<=1e-9 and abs(fd2-np.sum(glist[0]*v))<1e-6
 try:decompose(x,z,b,r,1e-9,fixed_pivots=piv[:3]);raise AssertionError('Insufficient anchor accepted')
 except RuntimeError as e:log(test='inadequate_anchor',status='REJECTED',reason=str(e))
