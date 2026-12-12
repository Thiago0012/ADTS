import numpy as np,json,sys,time,hashlib
from pathlib import Path
from engine_r5 import scf
from engine_r4 import scf as old
from derivatives_r5 import gradient
from stability_r5 import spin_lowest,lowest
from dispersion_r5 import d2
from adts_r5 import main
R={};grid=(24,10,20);W=np.array([[0.,0,0],[1.43,0,1.1],[-1.43,0,1.1]]);el=['O','H','H']
def save(k,v):R[k]=v;Path('final_R5.json').write_text(json.dumps(R,indent=2));print(k,v,flush=True)
# After all code changes: legacy gas regression.
for m in ['hf','mp2','lda','pbe']:
 a=old(el,W,method=m,grid=grid)['E'];b=scf(el,W,method=m,grid=grid)['E'];save('regression_'+m,dict(old=a,new=b,delta=b-a))
# analytic D2 derivative at contact and asymptotic limit
x=np.array([[0.,0,0],[0,0,6.]]);e,g=d2(['O','O'],x);fd=np.array([(d2(['O','O'],x+v.reshape(x.shape))[0]-d2(['O','O'],x-v.reshape(x.shape))[0])/.0002 for v in np.eye(x.size)*.0001]).reshape(x.shape);save('dispersion',dict(E=e,maxerr=float(np.max(abs(g-fd))),far_ratio=d2(['O','O'],x*4)[0]/d2(['O','O'],x*2)[0],expected_far=1/64))
# check final analytical restricted derivative after spin/LR generalization
out,g=gradient(el,W,method='pbe0',grid=grid);f=np.array([(scf(el,W+d.reshape(W.shape),method='pbe0',grid=grid,screen=0.)['E']-scf(el,W-d.reshape(W.shape),method='pbe0',grid=grid,screen=0.)['E'])/.002 for d in np.eye(W.size)*.001]).reshape(W.shape);save('gradient_recheck',dict(maxerr=float(np.max(abs(g-f))),translation=float(np.linalg.norm(g.sum(axis=0)))))
# Validate open-shell spin stability at the symmetric H3 TS (no spin-purity guarantee).
r=json.load(open('spin_R5.json'))['sto-3g_pbe0']['r_H3'];x=np.array([[0.,0,-r],[0,0,0],[0,0,r]]);o,d=scf(['H']*3,x,mult=2,method='pbe0',grid=(30,12,24),unrestricted=True,details=True);z=spin_lowest(o,d);z['S2']=o['S2'];save('H3_state',z)
# OH SCF failure reattempt only different grid/orientation, preserve earlier failure.
for label,x in [('OH_fine',np.array([[0.,0,0],[0,0,1.85]])),('OH_rotated',np.array([[0.,0,0],[1.85,0,0]]))]:
 try:
  v=scf(['O','H'],x,mult=2,method='pbe0',grid=(45,14,28),unrestricted=True,maxiter=300);save(label,dict(E=v['E'],residual=v['residual'],S2=v['S2'],iterations=v['iterations']))
 except Exception as e:save(label,dict(error=str(e)))
# Run CLI in process, so no repeated numba compilation.
for op in ['energy','gradient','stability']:
 sys.argv=['adts_r5.py',op,'inputs/H2O.xyz','--method','pbe0','--grid','24','10','20','--output','cli_R5_'+op+'.json'];code=main();save('cli_'+op,dict(exit=code,status=json.load(open('cli_R5_'+op+'.json'))['status']))
# CLI guard
sys.argv=['adts_r5.py','refine','inputs/H2O.xyz','--dielectric','78.4','--output','cli_R5_guard.json'];save('cli_guard',dict(exit=main(),status=json.load(open('cli_R5_guard.json'))['status']))
