import json,numpy as np
from scipy.linalg import eigh
from engine import integrals,scf,Oracle,occupations
from r2_reference import solve
from pathlib import Path
out={};x=np.array([[0.,0,0],[0,0,1.4]]);S,h,g,En=integrals(['H','H'],x);s,U=eigh(S);X=(U/np.sqrt(s))@U.T;e,s2,res=solve(X@h@X,np.einsum('ia,jb,kc,ld,ijkl->abcd',X,X,X,X,g,optimize=True),1,1);E=e+En;out['FCI_H2_new_integrals']=dict(E=E,historical=-1.137275943783,error=abs(E+1.137275943783),residual=res);assert abs(E+1.137275943783)<1e-9
out['gas_H2']=scf(['H','H'],x);assert abs(out['gas_H2']['E']+1.116714325)<1e-7
for n,f in [('bad_spin',lambda:occupations(['H','H'],0,2,2)),('collision',lambda:scf(['H','H'],np.zeros((2,3)))),('SCF_limit',lambda:scf(['H','H'],x,maxiter=1)),('budget',lambda:Oracle(['H','H'],budget=0).energy(x)),('solvent_derivative',lambda:Oracle(['H','H'],dielectric=78.4).gradient(x)),('unsupported_element',lambda:scf(['Xe'],[[0,0,0]]))]:
 try:f();out[n]='UNEXPECTED ACCEPT'
 except Exception as e:out[n]=str(e)
 assert out[n]!='UNEXPECTED ACCEPT'
print(out,flush=True);Path('regression.json').write_text(json.dumps(out,indent=2))
