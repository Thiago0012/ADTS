import bootstrap_r12
import numpy as np,json,tempfile,time
from pathlib import Path
from chol_adjoint_r9 import fixed,reverse,energy_adjoint as old_adj
from adjoint_r12 import reverse_blocks,energy_adjoint
from packed_eri_r12 import Factors
from resources_r7 import Resources
rng=np.random.default_rng(4032);results=[]
for n,r,tile in [(12,5,2),(80,20,7),(27261,40,8)]:
 # For realistic pair width, create a consistent lower-rank factor matrix directly.
 # Earlier rows are zero at future pivots? No requirement for reverse equality test.
 L=rng.normal(size=(r,n));p=np.arange(r);L[np.arange(r),p]=rng.uniform(.7,2,r);G=rng.normal(size=L.shape)
 with tempfile.TemporaryDirectory() as td:
  a=np.memmap(Path(td)/'G',dtype='float64',mode='w+',shape=G.shape);a[:]=G
  blocks=[L[k:k+9] for k in range(0,r,9)];old=reverse(L,p,G);new=reverse_blocks(blocks,p,a,tile);err=np.max(abs(old-new));scale=max(1,np.max(abs(old)));assert err/scale<1e-12;results.append(dict(pairs=n,rank=r,tile=tile,max_absolute_error=float(err),relative=float(err/scale)));a._mmap.close()
# A true PSD example and independent finite difference of fixed-pivot energy.
A0=rng.normal(size=(9,9));A=A0@A0.T+np.eye(9);p=[2,5,1,7];L=fixed(A,p);G=rng.normal(size=L.shape);H=rng.normal(size=A.shape);H=(H+H.T)/2
with tempfile.TemporaryDirectory() as td:
 a=np.memmap(Path(td)/'G',dtype='float64',mode='w+',shape=G.shape);a[:]=G;U=reverse_blocks([L[:2],L[2:]],p,a,2);analytic=sum(U[k]@H[:,j] for k,j in enumerate(p));fd=(np.sum(G*fixed(A+1e-5*H,p))-np.sum(G*fixed(A-1e-5*H,p)))/2e-5;assert abs(analytic-fd)<1e-8;results.append(dict(fixed_pivot_directional=float(analytic),finite_difference=float(fd),error=float(abs(analytic-fd))));a._mmap.close()
print(json.dumps(results,indent=2));Path(__file__).with_name('adjoint_tests.json').write_text(json.dumps(results,indent=2))
