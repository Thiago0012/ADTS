"""Conservative local saddle and downhill connection. Branch relaxation is not IRC."""
import numpy as np
from scipy.linalg import null_space
from scipy.optimize import minimize
from saddle_reference import refine,Oracle
A=.529177210903;K=627.509474

def align(x,y):
 a=x.mean(0);b=y.mean(0);u,_,v=np.linalg.svd((y-b).T@(x-a));return (y-b)@u@np.diag([1,1,np.linalg.det(u@v)])@v+a

def distance(x,y):
 d=np.linalg.norm(x-align(x,y),axis=1)*A;return float(np.sqrt(np.mean(d*d))),float(np.max(d))

def vib(x):
 y=x-x.mean(0);T=np.column_stack([np.tile(v,len(x)) for v in np.eye(3)]+[np.cross(v,y).ravel() for v in np.eye(3)]);return null_space(T.T)

def local(o,x,d,kind):
 x=np.array(x);V=vib(x)
 if not V.shape[1]:raise ValueError('No vibrational degrees')
 def geom(q):return x+(V@q).reshape(x.shape)
 def fun(q):e,g=o.eg(geom(q));return e,V.T@g.ravel()
 def grad(q):return fun(q)[1]
 def H(q):return o.hessian(geom(q),V)
 if kind=='opt':
  r=minimize(fun,np.zeros(V.shape[1]),method='L-BFGS-B',jac=True,options={'maxiter':d['geom_maxiter'],'gtol':d['gtol']*.1,'ftol':1e-14,'maxls':20});y=geom(r.x);info=dict(success=bool(r.success),message=str(r.message),iterations=int(r.nit))
 elif V.shape[1]==1:raise ValueError('Scalar saddle refinement not implemented in this runner')
 else:
  r=refine(Oracle(grad,H),np.zeros(V.shape[1]),rho=.12,maxiter=d['geom_maxiter'],gtol=d['gtol']*.1,ctol=d['ctol'],maxdist=2.);y=geom(np.array(r['x']));info=r
 return y,info

def classify(o,x,d):
 e,g=o.eg(x);V=vib(x);H=o.hessian(x,V);w,U=np.linalg.eigh(H);H2=o.hessian(x,V,h=d['hess_step']/2);w2,U2=np.linalg.eigh(H2);err=float(np.linalg.norm(H2-H,2));cut=max(d['ctol'],2*err);neg=int(np.sum(w2<-cut));near=int(np.sum(abs(w2)<=cut));ok=float(np.linalg.norm(g))<=d['gtol'] and near==0
 return dict(E=e,gradient_norm=float(np.linalg.norm(g)),index=neg,near_zero=near,eigenvalues=w2.tolist(),hessian_step_error=err,threshold=cut,stationary=bool(ok),kind=('index1' if neg==1 else 'minimum' if neg==0 else 'higher_index') if ok else 'unconfirmed',hessian_reduced=H2.tolist()),V@U2[:,0]

def connect(o,x,d,classification,mode):
 if classification['kind']!='index1':raise ValueError('Nuclear index-one and stationary criteria required')
 result=[]
 for sign in (-1,1):
  seed=x+sign*d['branch_displacement']*mode.reshape(x.shape);e,_=o.eg(seed)
  if e>=classification['E']:result.append(dict(sign=sign,status='not_downhill'));continue
  # Steepest-descent steps with monotone backtracking, then minimum polish.
  z=seed;path=[dict(E=e,x=z.tolist())]
  for i in range(d['branch_maxiter']):
   e,g=o.eg(z);v=-vib(z)@(vib(z).T@g.ravel());norm=np.linalg.norm(v)
   if norm<d['gtol']:break
   step=min(d['branch_step'],norm*4);accepted=False
   for _ in range(15):
    y=z+step*(v/norm).reshape(z.shape);ey,_=o.eg(y)
    if ey<e:accepted=True;break
    step*=.5
   if not accepted:break
   z=y;path.append(dict(E=ey,x=z.tolist()))
  cfg=dict(d,geom_maxiter=d['branch_maxiter']);z,info=local(o,z,cfg,'opt');c,_=classify(o,z,d);status='minimum_recovered' if c['kind']=='minimum' and c['E']<classification['E'] else 'inconclusive';matches={k:dict(zip(('rmsd_A','max_atom_A'),distance(z,np.array(t)))) for k,t in d['endpoints'].items()}
  result.append(dict(sign=sign,status=status,x=z.tolist(),classification=c,optimizer=info,path=path,matches=matches))
 return result
