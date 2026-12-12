import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['NUMBA_NUM_THREADS']='4'
from pathlib import Path
import sys,json,time,hashlib
import numpy as np
D=Path(__file__).resolve().parent; sys.path.insert(0,str(D/'ADTS_Motor_Independente_v0.17'))
from engine_r5 import scf
r=json.load(open('/mnt/data/ADTS_V5_resultados.json'));root=Path('/mnt/data/adts_v5_work')
rows=[]; f=D/'inputs';f.mkdir(exist_ok=True)
for k in ('C_TS1','P14_TS1','C_TS2','P14_TS2'):
 for p in 'RPT':
  path=(root/r[k][p]['path']).with_suffix('.engrad');v=[l.strip() for l in path.read_text().splitlines() if l.strip() and not l.lstrip().startswith('#')];n=int(v[0]); e=float(v[1]); assert abs(e-r[k][p]['E'])<1e-7; a=np.array([list(map(float,l.split())) for l in v[2+3*n:2+4*n]]); els=[{1:'H',8:'O',14:'Si'}[int(z)] for z in a[:,0]];x=a[:,1:]; name=f'{k}_{p}'; (f/f'{name}.xyz').write_text(f'{n}\n{ name } source {path.relative_to(root)}\n'+''.join(f'{el} '+ ' '.join(f'{a:.12f}' for a in xx*.529177210903)+'\n' for el,xx in zip(els,x)));rows.append(dict(name=name,el=els,x=x.tolist(),reference_E=e,source=str(path.relative_to(root)),sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
(D/'inputs.json').write_text(json.dumps(rows,indent=2))
if '--prepare' in sys.argv:sys.exit()
order=['C_TS1_R','C_TS1_T','P14_TS1_R','P14_TS1_T','C_TS1_P','P14_TS1_P','C_TS2_R','C_TS2_T','C_TS2_P','P14_TS2_R','P14_TS2_T','P14_TS2_P']
res=[]
for name in order:
 row=next(x for x in rows if x['name']==name);t=time.monotonic();out={'name':name,'reference_E':row['reference_E']}
 try:out.update(scf(row['el'],row['x'],-1,1,'sto-3g','pbe0',grid=(24,10,20),eri='chol'))
 except Exception as e:out['error']=repr(e)
 out['seconds']=time.monotonic()-t;res.append(out);(D/'reference_v17.json').write_text(json.dumps(res,indent=2));print(name,out.get('E'),out.get('error'),out['seconds'],flush=True)
