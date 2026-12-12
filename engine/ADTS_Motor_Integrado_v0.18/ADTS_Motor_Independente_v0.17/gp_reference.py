"""GP class extracted unchanged from R1 run_r1.py; general fixed chart."""
import numpy as np
from scipy.linalg import cho_factor,cho_solve
class GP:
 # General d-dimensional, energy and all chart gradient components; constant prior.
 def __init__(self,X,E,G,scales=((.35,.04),(1.3,.06))):
  self.X=np.asarray(X);self.scales=scales;self.mean=float(np.mean(E));self.d=self.X.shape[1];Y=np.column_stack([np.asarray(E)-self.mean,G]).ravel();K=self.k(self.X,self.X);self.s=np.sqrt(np.diag(K));C=K/self.s[:,None]/self.s[None,:];C=(C+C.T)/2+np.diag((np.tile([1e-7]+[1e-6]*self.d,len(X))/self.s)**2);ev=np.linalg.eigvalsh(C);j=max(1e-10,(ev[-1]-1e9*ev[0])/(1e9-1));self.cf=cho_factor(C+j*np.eye(len(C)));self.a=cho_solve(self.cf,Y/self.s)
 def k(self,X,Z):
  d=X[:,None,:]-Z[None,:,:];n,m=len(X),len(Z);p=self.d;K=np.zeros((n,p+1,m,p+1))
  for ell,amp in self.scales:
   L=ell**2;k=amp**2*np.exp(-np.sum(d*d,axis=-1)/(2*L));K[:,0,:,0]+=k;K[:,1:,:,0]+=(-d*k[:,:,None]/L).transpose(0,2,1);K[:,0,:,1:]+=d*k[:,:,None]/L
   K[:,1:,:,1:]+=(k[:,:,None,None]*(np.eye(p)[None,None,:,:]/L-d[:,:,:,None]*d[:,:,None,:]/L**2)).transpose(0,2,1,3)
  return K.reshape(n*(p+1),m*(p+1))
 def predict(self,q):
  K=self.k(np.array(q)[None,:],self.X)/self.s;v=K@self.a;v[0]+=self.mean;return v
 def std(self,q):
  K=self.k(np.array(q)[None,:],self.X)/self.s;v=np.diag(self.k(np.array(q)[None,:],np.array(q)[None,:]))-np.sum(K*cho_solve(self.cf,K.T).T,axis=1);return np.sqrt(np.maximum(v,0))
 def g(self,q):return self.predict(q)[1:]
 def H(self,q,h=1e-4):
  H=np.column_stack([(self.g(q+h*u)-self.g(q-h*u))/(2*h) for u in np.eye(len(q))]);return (H+H.T)/2

