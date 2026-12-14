import os,sys,time,json,tempfile
from pathlib import Path
sys.path.insert(0,os.environ['ADTS_SOURCE']+'/R12');import bootstrap_r12
import numpy as np
from numba import set_num_threads
from threadpoolctl import threadpool_limits
from resources_r12 import JobResources
from energy_r27 import scf
from input_r27 import parse

def main():
 set_num_threads(2);root=Path(os.environ.get('ADTS_R27_EVIDENCE','/mnt/data/adts_r27'));d=parse(root/'cli/lc_silicic.inp');x=np.asarray(d['geometry']);els=d['elements'];g=np.array(json.loads((root/'cli/lc_silicic.summary.json').read_text())['gradient']);v=np.random.default_rng(27).normal(size=x.shape);v-=v.mean(0);v/=np.linalg.norm(v);h=5e-4;E=[];ts=[]
 with tempfile.TemporaryDirectory() as t,threadpool_limits(limits=2):
  r=JobResources(800,Path(t),256)
  for sign in [-1,1]:
   t0=time.perf_counter();a=scf(els,x+sign*h*v,name='sto-3g',method='lc-lda-pbec',omega=.3,grid=(50,29,1),chol_tol=1e-10,res=r);E.append(a['E']);ts.append(time.perf_counter()-t0);print('SP',sign,E[-1],ts[-1],flush=True)
 fd=(E[1]-E[0])/(2*h);gdot=float(np.sum(g*v));out=dict(h_bohr=h,direction=v.tolist(),energies=E,directional_gradient=gdot,finite_difference=fd,error=abs(fd-gdot),passed=bool(abs(fd-gdot)<3e-6),seconds=ts,scope='one direction only; no angular or reaction validation');(root/'silicic_fd.json').write_text(json.dumps(out,indent=2)+'\n');print(out,flush=True)
if __name__=='__main__':main()
