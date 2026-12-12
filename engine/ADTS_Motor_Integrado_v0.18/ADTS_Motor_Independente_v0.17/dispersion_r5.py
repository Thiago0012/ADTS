"""Pairwise Grimme D2, PBE s6=.75; other scales explicitly user-specified, not D3."""
import numpy as np
from scipy.special import expit
TABLE={'H':(.14,1.001),'He':(.08,1.012),'C':(1.75,1.452),'N':(1.23,1.397),'O':(.70,1.342),'F':(.75,1.287),'Na':(5.71,1.144),'Al':(10.79,1.639),'Si':(9.23,1.716),'Cl':(5.07,1.639)}
BOHR=.529177210903
# J nm^6 mol^-1 -> Eh bohr^6
CONV=1e6/(2625499.6394799*BOHR**6)
def d2(els,x,s6=.75):
 if not np.isfinite(s6) or s6<0:raise ValueError('Invalid s6')
 x=np.asarray(x,float);c,r=np.array([TABLE[e] for e in els]).T;r=r/BOHR;g=np.zeros_like(x);E=0.
 for i in range(len(x)):
  for j in range(i):
   v=x[i]-x[j];R=np.linalg.norm(v);R0=r[i]+r[j]
   if R<.35:raise ValueError('Collision')
   f=expit(20*(R/R0-1));k=s6*CONV*np.sqrt(c[i]*c[j]);E-=k*f/R**6;der=k*(6*f/R**7-20*f*(1-f)/(R0*R**6));g[i]+=der*v/R;g[j]-=der*v/R
 return float(E),g
