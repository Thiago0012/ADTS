import numpy as np,json
from scipy.linalg import eigh
from engine_r5 import integrals
from r2_reference import solve
x=np.array([[0.,0,0],[0,0,1.4]]);S,h,g,En=integrals(['H','H'],x);s,U=eigh(S);X=(U/np.sqrt(s))@U.T;e,s2,res=solve(X@h@X,np.einsum('ia,jb,kc,ld,ijkl->abcd',X,X,X,X,g,optimize=True),1,1);E=e+En;r=dict(E=E,historical=-1.137275943783,error=abs(E+1.137275943783),residual=res);assert r['error']<1e-9;open('fci_recheck_R5.json','w').write(json.dumps(r,indent=2));print(r)
