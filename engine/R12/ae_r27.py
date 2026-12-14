"""Experimental fixed-coefficient, differentiable pair delta model.
Not a density functional; no production parameters. Fit to energy differences
and Cartesian gradients using explicit geometry-family anchors. Atomic units.
"""
import numpy as np
from dataclasses import dataclass

@dataclass(frozen=True)
class PairDelta:
    pairs: tuple
    centers: tuple=(1.1,1.5,1.9,2.3,3.0)
    width: float=.55
    cutoff: float=5.
    def features(self,els,x):
        x=np.asarray(x,float);c=np.asarray(self.centers);n=len(c);pairs={tuple(k):i for i,k in enumerate(self.pairs)};f=np.zeros(len(pairs)*n);g=np.zeros((len(x),3,len(f)))
        if x.shape!=(len(els),3) or not np.isfinite(x).all() or self.width<=0 or self.cutoff<=0:raise ValueError('Invalid model or geometry')
        for i in range(len(els)):
            for j in range(i):
                key=tuple(sorted((els[i],els[j])))
                if key not in pairs:raise ValueError('Untrained element pair '+str(key))
                d=x[i]-x[j];r=np.linalg.norm(d)
                if r<.35:raise ValueError('Near nuclear collision')
                if r>=self.cutoff:continue
                t=r/self.cutoff;cut=1-10*t**3+15*t**4-6*t**5;dc=(-30*t*t+60*t**3-30*t**4)/self.cutoff
                z=np.exp(-.5*((r-c)/self.width)**2);val=cut*z;drv=z*(dc-cut*(r-c)/self.width**2);sl=slice(pairs[key]*n,(pairs[key]+1)*n);f[sl]+=val;v=d[:,None]/r*drv[None,:];g[i,:,sl]+=v;g[j,:,sl]-=v
        return f,g
    def evaluate(self,els,x,theta):
        f,g=self.features(els,x);theta=np.asarray(theta,float)
        if theta.shape!=f.shape or not np.isfinite(theta).all():raise ValueError('Invalid coefficients')
        return float(f@theta),g@theta

def fit(model,records,energy_scale=.001,gradient_scale=.01,regularization=1e-4):
    # Fit on relative deltas within each family: identical elements/order, charge and mult.
    # Gradient residual units normalized separately. Family anchors must be training records.
    if min(energy_scale,gradient_scale,regularization)<=0:raise ValueError('Positive scales required')
    anchors={};A=[];y=[]
    for r in records:
        f,g=model.features(r['elements'],r['x']);de=r['ref_E']-r['base_E'];dg=np.asarray(r['ref_g'])-np.asarray(r['base_g']);ident=(tuple(r['elements']),r['charge'],r['mult']);fam=r['family']
        if fam not in anchors:anchors[fam]=(ident,f,de)
        old,fa,ea=anchors[fam]
        if old!=ident:raise ValueError('Inconsistent family identity')
        A.append((f-fa)[None,:]/energy_scale);y.append(np.array([(de-ea)/energy_scale]));A.append(g.reshape(-1,len(f))/gradient_scale/np.sqrt(dg.size));y.append(dg.ravel()/gradient_scale/np.sqrt(dg.size))
    X=np.concatenate(A);b=np.concatenate(y);n=X.shape[1];theta=np.linalg.lstsq(np.vstack([X,np.sqrt(regularization)*np.eye(n)]),np.r_[b,np.zeros(n)],rcond=None)[0]
    return theta,dict(rank=int(np.linalg.matrix_rank(X)),features=n,rows=len(b),regularization=regularization,energy_scale=energy_scale,gradient_scale=gradient_scale)
