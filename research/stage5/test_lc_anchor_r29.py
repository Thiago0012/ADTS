"""Experimental molecular LC fixed-anchor test. Not enabled for OPTTS."""
import sys,json,time,tempfile
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'R12'))
import bootstrap_r12
import numpy as np
from numba import set_num_threads
from threadpoolctl import threadpool_limits
from resources_r12 import JobResources
from engine_r29_lc import scf
from gradient_r29_lc import gradient
from contract_r28 import validate_gradient,validate_electronic
from energy_r28 import specification
out=Path(sys.argv[1]);els=('H','H');x=np.array([[0.,0.,-.7],[0.,0.,.7]]);v=np.array([[0.,0.,-1.],[0.,0.,1.]])/np.sqrt(2);spec=specification('lc-lda-pbec',omega=.3);result={'status':'incomplete','scope':'H2 STO-3G restricted gas-phase LC, common full and LR pivots; not TS or external qualification','cases':[]}
def save():out.write_text(json.dumps(result,indent=2,allow_nan=False,default=lambda z:z.item())+'\n')
save();set_num_threads(2)
with tempfile.TemporaryDirectory() as tmp,threadpool_limits(limits=2):
 kw=dict(method='lc-lda-pbec',grid=(75,41,1),chol_tol=1e-12,res=JobResources(400,Path(tmp),128))
 r=scf(els,x,**kw);validate_electronic(r,2,spec);kw['fixed_pivots']=r['eri_meta']['pivots'];kw['lr_fixed_pivots']=r['lr_eri_meta']['pivots'];kw['chol_tol']=1e-10
 a,g=gradient(els,x,**kw);validate_gradient(a,g,x.shape,2,spec);result.update(center_energy=a['E'],center_gradient=g.tolist(),full_pivots=kw['fixed_pivots'],lr_pivots=kw['lr_fixed_pivots']);save()
 for h in (.001,.0005):
  vals=[]
  for sign in (-1,1):
   b=scf(els,x+sign*h*v,**kw);validate_electronic(b,2,spec);assert b['lr_eri_meta']['pivots']==kw['lr_fixed_pivots'];assert b['eri_meta']['pivots']==kw['fixed_pivots'];vals.append(b['E'])
  err=abs((vals[1]-vals[0])/(2*h)-np.sum(g*v));result['cases'].append(dict(h=h,energies=vals,error=float(err),passed=bool(err<=1e-6)));save()
 result['status']='sampled_pass' if all(c['passed'] for c in result['cases']) else 'sampled_fail';save()
print(json.dumps(result,indent=2));raise SystemExit(0 if result['status']=='sampled_pass' else 2)
