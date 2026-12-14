"""Cross-overlap projection with co-moving AO metric transport when projection loses rank.
The fallback is an isometry between labeled AO coefficient spaces, not a claim
that orbitals are identical in real space. Every guess must be reconverged.
"""
import numpy as np
from scipy.linalg import eigh
from scf_control_r17 import cross_overlap, project_guess as project_r17

def project_guess(x,S,b,seed,occ):
 old,C=seed
 if old.shape!=x.shape or np.max(np.linalg.norm(old-x,axis=1))>.35:raise ValueError('Orbitals outside geometry trust radius (0.35 bohr)')
 try:
  P,q=project_r17(x,S,b,seed,occ);return P,q,'cross_overlap',None
 except (ValueError,np.linalg.LinAlgError) as reason:
  # The fixed-label AO basis moves with the nuclei. Lowdin metric isometry
  # transports even core orbitals whose laboratory-frame overlap is small.
  So=cross_overlap(old,old,*b);so,Uo=eigh(So);sn,Un=eigh(S)
  if min(so[0],sn[0])<1e-8:raise ValueError('Near-linear AO dependency in transport')
  L=(Un/np.sqrt(sn))@Un.T@((Uo*np.sqrt(so))@Uo.T);out=[];quality=[]
  for c,n in zip(C,occ):
   if c.shape!=(len(S),n) or not np.isfinite(c).all():raise ValueError('Invalid occupied seed')
   if not n:out.append(np.zeros_like(S));quality.append(1.);continue
   oldgram=c.T@So@c
   if np.max(abs(oldgram-np.eye(n)))>1e-7:raise ValueError('Old orbitals fail metric orthogonality')
   Y=L@c;gram=Y.T@S@Y
   if np.max(abs(gram-np.eye(n)))>1e-7:raise ValueError('Transport failed metric orthogonality')
   p=Y@Y.T
   if abs(np.sum(S*p)-n)>1e-8 or np.linalg.norm(p@S@p-p)>1e-7:raise ValueError('Transport failed metric density checks')
   out.append(p);quality.append(float(np.linalg.eigvalsh(gram)[0]))
  return np.asarray(out),min(quality),'moving_AO_metric',str(reason)
