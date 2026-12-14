import bootstrap_r12
from pathlib import Path
from tempfile import TemporaryDirectory
from input_r17 import parse
from input_r16 import parse as parse16
from scf_control_r17 import OrbitalMemory,project_guess,cross_overlap
from basis_r7 import basis
from scipy.linalg import eigh
import numpy as np,json
from grid_r17 import cache_plan

def main():
 with TemporaryDirectory() as d:
  p=Path(d)/'test.inp';base='! PBE0 STO-3G SP ADTS-SOLV(Water){}\n* xyz 0 1\nH 0 0 0\nH 0 0 .74\n*\n'
  p.write_text(base.format(''));a=parse(p);b=parse16(p);assert all(a[k]==v for k,v in b.items())
  for opts,mode,cache in [(' TightSCF','adaptive',True),(' AdaptiveSCF NoGridCache','adaptive',False),(' LegacySCF','legacy',False)]:
   p.write_text(base.format(opts));c=parse(p);assert c['scf_mode']==mode and c['grid_cache']==cache
  p.write_text(base.format(' TightSCF LegacySCF'))
  try:parse(p)
  except ValueError:pass
  else:raise AssertionError('conflict accepted')
  b=basis(('H','H'),'sto-3g');x=np.array([[0.,0.,0.],[0.,0.,1.4]]);S=cross_overlap(x,x,*b);e,U=eigh(S);C=(U/np.sqrt(e))[:,:1];m=OrbitalMemory();m.remember(x,(C,C),(1,1));y=x.copy();y[1,2]+=.03;T=cross_overlap(y,y,*b);P,q=project_guess(y,T,b,m.nearest(y),(1,1));assert np.max(abs(P[0]@T@P[0]-P[0]))<1e-10 and abs(np.sum(P[0]*T)-1)<1e-10
  assert m.nearest(y+2.) is None
  assert cache_plan(233,17,(45,14,28),2800*1024**2)['mode']=='stream'
  assert cache_plan(233,17,(45,14,28),96000*1024**2)['mode']=='memory'
  print(json.dumps(dict(parser='PASS',projection_trace=float(np.sum(P[0]*T)),projection_min=q,legacy_compatibility='PASS',memory_fallback='PASS')))
if __name__=='__main__':main()
