import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['NUMBA_NUM_THREADS']='2'
import sys,time,json,numpy as np
from pathlib import Path
D=Path(__file__).resolve().parent;sys.path.insert(0,str(D/'ADTS_Motor_Independente_v0.17'))
import engine_r5 as e
from fast_eri import install
old=install();rows=json.load(open(D/'inputs.json'))
x=np.array([[0.,0.,0.],[1.4,0.,0.],[0.,1.8,0.]]);els=['O','H','H'];a=old(els,x,'sto-3g',0);b=e.integrals(els,x,'sto-3g',0);err=[float(np.max(abs(i-j))) for i,j in zip(a,b)];print('audit water',err,flush=True);assert max(err)<1e-10
(D/'fast_integral_audit.json').write_text(json.dumps({'water_max_error':err},indent=2))
res=[]
order=['C_TS1_R','C_TS1_T','P14_TS1_R','P14_TS1_T','C_TS1_P','P14_TS1_P','C_TS2_T','C_TS2_P','P14_TS2_T','P14_TS2_P','C_TS2_R','P14_TS2_R']
for name in order:
 row=next(r for r in rows if r['name']==name);t=time.monotonic();out={'name':name,'reference_E':row['reference_E']}
 try:out.update(e.scf(row['el'],row['x'],-1,1,'sto-3g','pbe0',grid=(24,10,20),eri='dense'))
 except Exception as ex:out['error']=repr(ex)
 out['seconds']=time.monotonic()-t;res.append(out);(D/'fast_results.json').write_text(json.dumps(res,indent=2));print(name,out.get('E'),out.get('error'),out['seconds'],flush=True)
