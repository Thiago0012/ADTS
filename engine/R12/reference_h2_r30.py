"""Independent closed-form restricted HF H2/STO-3G reference (s Gaussians only).
No ADTS integral, SCF, gradient or Cholesky routines are used by reference().
Same tabulated basis, independent equations; not an external program.
"""
from itertools import product
from math import pi,sqrt,exp,erf
import numpy as np
A=np.array([3.425250914,.6239137298,.168855404])
C=np.array([.1543289673,.5353281423,.4446345422])
def F(t):return 1. if t<1e-15 else sqrt(pi)*erf(sqrt(t))/(2*sqrt(t))
def primitive(a,b,x,y):
    p=a+b;mu=a*b/p;P=(a*x+b*y)/p;k=exp(-mu*(x-y)**2);s=(pi/p)**1.5*k
    return p,mu,P,k,s

def reference(R):
    if R<=0:raise ValueError('positive R required')
    w=C*(2*A/pi)**.75
    norm=sum(w[i]*w[j]*primitive(A[i],A[j],0.,0.)[-1] for i,j in product(range(3),repeat=2));w=w/sqrt(norm)
    nuclei=(0.,float(R));S=np.zeros((2,2));H=S.copy();I=np.zeros((2,2,2,2))
    for i,j in product(range(2),repeat=2):
        for u,v in product(range(3),repeat=2):
            p,mu,P,k,s=primitive(A[u],A[v],nuclei[i],nuclei[j]);fac=w[u]*w[v];S[i,j]+=fac*s
            H[i,j]+=fac*(mu*(3-2*mu*(nuclei[i]-nuclei[j])**2)*s-2*pi/p*k*sum(F(p*(P-X)**2) for X in nuclei))
    for i,j,k,l in product(range(2),repeat=4):
        for u,v,a,b in product(range(3),repeat=4):
            p,_,P,k1,_=primitive(A[u],A[v],nuclei[i],nuclei[j]);q,_,Q,k2,_=primitive(A[a],A[b],nuclei[k],nuclei[l]);I[i,j,k,l]+=w[u]*w[v]*w[a]*w[b]*2*pi**2.5/(p*q*sqrt(p+q))*k1*k2*F(p*q/(p+q)*(P-Q)**2)
    c=np.ones(2)/sqrt(float(np.ones(2)@S@np.ones(2)))
    return float(2*c@H@c+np.einsum('i,j,k,l,ijkl',c,c,c,c,I)+1/R)

def run():
    import bootstrap_r12
    import tempfile,time,json
    from numba import set_num_threads
    from threadpoolctl import threadpool_limits
    from resources_r12 import JobResources
    from pathlib import Path
    from energy_r28 import gradient,specification
    from contract_r30 import validate_gradient
    set_num_threads(2);rows=[]
    with tempfile.TemporaryDirectory() as td,threadpool_limits(limits=2):
        res=JobResources(500,Path(td),64)
        for R in (1.2,1.4,1.6,1.8):
            x=np.array([[0.,0.,0.],[0.,0.,R]]);start=time.monotonic();o,g=gradient(['H','H'],x,method='hf',name='sto-3g',res=res,chol_tol=1e-11);validate_gradient(o,g,x.shape,2,specification('hf'));ref=reference(R);h=1e-4;fd=(reference(R-2*h)-8*reference(R-h)+8*reference(R+h)-reference(R+2*h))/(12*h)
            row=dict(R_bohr=R,E_ADTS=o['E'],E_reference=ref,energy_error=abs(o['E']-ref),gradient_ADTS=float(g[1,2]),gradient_reference=fd,gradient_error=abs(g[1,2]-fd),seconds=time.monotonic()-start);rows.append(row);print(json.dumps(row),flush=True)
    passed=all(r['energy_error']<=2e-7 and r['gradient_error']<=2e-7 for r in rows)
    return dict(scope='independent closed-form RHF H2/STO-3G near equilibrium; not independent software or chemical accuracy',rows=rows,passed=passed)
if __name__=='__main__':
    import json,sys
    from pathlib import Path
    r=run();Path(sys.argv[1]).write_text(json.dumps(r,indent=2)+'\n');raise SystemExit(0 if r['passed'] else 1)
