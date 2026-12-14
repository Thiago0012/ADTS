"""Fixed AO density GC2 derivative regression with diffuse Cartesian d functions."""
import bootstrap_r12
import numpy as np, tempfile, json, argparse
from pathlib import Path
from numba import set_num_threads,config
from threadpoolctl import threadpool_limits
from basis_r7 import basis,Z
from resources_r7 import Resources
from solvent_r16 import SolvationField,explicit_gradient

def main():
 p=argparse.ArgumentParser();p.add_argument('--output',required=True);a=p.parse_args();els=['O','H'];x=np.array([[.1,.2,.3],[1.71,.41,-.23]]);b=basis(tuple(els),'6-31+g(d,p)-6d');z=np.array([Z[e] for e in els],float);rng=np.random.default_rng(2026);D=rng.normal(size=(len(b[0]),len(b[0])));D=(D+D.T)*.025
 set_num_threads(min(4,config.NUMBA_NUM_THREADS))
 with tempfile.TemporaryDirectory() as td,threadpool_limits(limits=1):
  res=Resources(800,td,64)
  def energy(xx,grad=False):
   f=SolvationField(els,xx,b,z,78.4,110,res,solver='dense',scheme='lebedev-gc2')
   try:return (f.compute(D)[0],explicit_gradient(els,xx,b,z,f,D,110)) if grad else f.compute(D)[0]
   finally:f.close()
  e,g=energy(x,True);fd=np.empty_like(x);h=1e-4
  for i in range(x.size):
   dx=np.zeros_like(x);dx.flat[i]=h;fd.flat[i]=(energy(x+dx)-energy(x-dx))/(2*h)
  out=dict(basis='6-31+G(d,p)-6d',norb=len(b[0]),max_angular_momentum=int(b[1].sum(1).max()),density='synthetic symmetric; not SCF',fd_error=float(np.max(abs(fd-g))),translation=float(np.max(abs(g.sum(0)))))
  assert out['fd_error']<2e-6;Path(a.output).write_text(json.dumps(out,indent=2));print(out,flush=True)
if __name__=='__main__':main()
