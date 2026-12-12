import os
os.environ['OPENBLAS_NUM_THREADS']='2';os.environ['NUMBA_NUM_THREADS']='4'
import numpy as np,json,time
from engine import scf
from pathlib import Path
rows=[]
for row in json.load(open('real.json')):
 t=time.time();a=dict(file=row['file'],sha256=row['sha256'])
 try:a.update(scf(row['elements'],row['x'],-1,1,'sto-3g','pbe',grid=(35,12,24),eri='chol',maxiter=120));a['seconds']=time.time()-t
 except Exception as e:a['error']=repr(e)
 rows.append(a);print(a,flush=True);Path('real_pbe.json').write_text(json.dumps(rows,indent=2))
