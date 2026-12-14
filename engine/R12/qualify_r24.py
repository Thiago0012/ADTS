"""Native ADTS directional energy/gradient qualification on molecular geometries."""
import bootstrap_r12
import json,time,tempfile,traceback,os
from pathlib import Path
import numpy as np
from numba import set_num_threads
from threadpoolctl import threadpool_limits
from resources_r12 import JobResources
from engine_r23 import scf
from gradient_r23 import gradient
V=np.array([(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)])/np.sqrt(3)
W=[[0,0,0],[1.43,0,1.1],[-1.43,0,1.1]]
CASES=[('H2O_HF',('O','H','H'),W,{}),('OH_HF_doublet',('O','H'),[[0,0,0],[0,0,1.85]],{'mult':2}),('OH_minus_PBE0',('O','H'),[[0,0,0],[0,0,1.85]],{'charge':-1,'method':'pbe0'}),('H2O_PBE',('O','H','H'),W,{'method':'pbe'}),('H2O_PBE0',('O','H','H'),W,{'method':'pbe0'}),('H2O_PBE0_GC1',('O','H','H'),W,{'method':'pbe0','dielectric':78.4,'surface_n':26}),('SiOH4_HF',('Si','O','O','O','O','H','H','H','H'),[[0,0,0]]+(V*3.08).tolist()+(V*4.90).tolist(),{})]
def main():
 set_num_threads(2);target=Path(os.environ['ADTS_QUAL_RESULTS']);records=[]
 with tempfile.TemporaryDirectory() as tmp,threadpool_limits(limits=2):
  res=JobResources(768,Path(tmp),64)
  for name,els,xx,extra in CASES:
   if os.getenv('ADTS_CASES') and name not in os.getenv('ADTS_CASES').split(','):continue
   x=np.asarray(xx,float);kw=dict(method='hf',name='sto-3g',grid=(30,12,24),chol_tol=1e-10,res=res);kw.update(extra)
   print('START',name,flush=True);start=time.perf_counter()
   try:
    a,g=gradient(els,x,**kw);t1=time.perf_counter()-start
    v=np.random.default_rng(42).normal(size=x.shape);v-=v.mean(0);v/=np.linalg.norm(v)
    h=1e-3;ee=[scf(els,x+s*h*v,**kw)['E'] for s in (-1,1)]
    fd=(ee[1]-ee[0])/(2*h);err=abs(fd-np.sum(v*g));start2=time.perf_counter();a2,g2=gradient(els,x,**kw);t2=time.perf_counter()-start2
    rec=dict(case=name,status='passed' if err<3e-6 and np.max(abs(g2-g))<1e-8 and abs(a2['E']-a['E'])<1e-10 else 'failed',elements=els,geometry_bohr=x.tolist(),method=kw['method'],charge=kw.get('charge',0),multiplicity=kw.get('mult',1),dielectric=kw.get('dielectric'),basis=kw['name'],grid=kw['grid'],E=a['E'],gradient=g.tolist(),gradient_norm=float(np.linalg.norm(g)),fd_error=float(err),closure=a['energy_ledger']['closure_error'],net_force=float(np.linalg.norm(g.sum(0))),net_torque=float(np.linalg.norm(np.cross(x-x.mean(0),g).sum(0))),first_Eg_s=t1,repeat_Eg_s=t2,repeat_E_error=abs(a2['E']-a['E']),repeat_g_error=float(np.max(abs(g2-g))),norb=a['norb'],iterations=a['iterations'],rank=a['eri_meta'].get('rank'),terms=a['energy_ledger']['terms'])
   except Exception as e:rec=dict(case=name,status='error',error=str(e),trace=traceback.format_exc())
   records.append(rec);target.write_text(json.dumps(records,indent=2)+'\n');print('RESULT',json.dumps(rec),flush=True)
if __name__=='__main__':main()
