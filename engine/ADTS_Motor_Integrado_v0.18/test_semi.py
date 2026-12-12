import sys,os,json,time
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['NUMBA_NUM_THREADS']='1';sys.path.insert(0,'ADTS_Motor_Independente_v0.17')
import numpy as np
from semi_gradient_r6 import gradient
from semiempirical_r4 import scf_valence
r=json.load(open('inputs.json'));cases=[('H2',['H','H'],np.array([[0,0,0],[1.4,.1,0]]),0,1),('H2O',['O','H','H'],np.array([[0,0,0],[1.7,.3,0],[-.2,1.8,.1]]),0,1),('OH',['O','H'],np.array([[0,0,0],[1.8,.2,.1]]),0,2),('C_RC',r[0]['el'],np.array(r[0]['x']),-1,1)]
res=[]
for name,el,x,c,m in cases:
 t=time.monotonic();a,g=gradient(el,x,c,m);b=scf_valence(el,x,c,m);h=1e-4;fd=np.array([(scf_valence(el,x+u.reshape(x.shape),c,m)['E']-scf_valence(el,x-u.reshape(x.shape),c,m)['E'])/(2*h) for u in np.eye(x.size)*h]).reshape(x.shape);row=dict(name=name,E=a['E'],energy_error=abs(a['E']-b['E']),max_error=float(np.max(abs(fd-g))),translation=float(np.linalg.norm(g.sum(0))),seconds=time.monotonic()-t);res.append(row);print(row,flush=True);assert row['max_error']<2e-6 and row['energy_error']<1e-10
open('semi_gradient_audit.json','w').write(json.dumps(res,indent=2))
