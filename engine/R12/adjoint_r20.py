"""Condition-guarded inner projection. Never use a partially mutated adjoint."""
import numpy as np
from scipy.linalg.lapack import get_lapack_funcs
from scipy.linalg import solve_triangular
from adjoint_r12 import emit, reverse_blocks
from adjoint_r19 import initial_adjoint

def condition(blocks,pivots):
    R=np.vstack([b[:,pivots] for b in blocks]);lower=float(np.max(abs(np.tril(R,-1))))
    if not np.isfinite(R).all() or lower>1e-9 or np.min(np.diag(R))<=0:raise ValueError('Invalid pivot triangular factor')
    rc,info=get_lapack_funcs('trcon',(R,))(np.triu(R),norm='1',uplo='U',diag='N')
    if info or not np.isfinite(rc) or rc<=0:raise ValueError('Cannot estimate triangular condition')
    return float(rc)

def checked_inner(blocks,pivots,G,chunk=256):
    R=np.triu(np.vstack([b[:,pivots] for b in blocks]));r,n=G.shape;Wbar=np.zeros((r,r));worst=0.
    for i in range(0,n,chunk):
        j=min(n,i+chunk);L=np.vstack([b[:,i:j] for b in blocks]);A=np.array(G[:,i:j]);K=solve_triangular(R,L,lower=False);U=solve_triangular(R,A,lower=False)
        for orig,sol in ((L,K),(A,U)):
            rel=float(np.max(abs(R@sol-orig))/max(np.max(abs(orig)),1e-300));worst=max(worst,rel)
            if not np.isfinite(rel) or rel>1e-9:raise RuntimeError('Triangular adjoint solve residual exceeds 1e-9')
        Wbar-=.5*(U@K.T);G[:,i:j]=U
    Wbar=(Wbar+Wbar.T)*.5;G[:,pivots]+=Wbar
    for i in range(0,n,chunk):
        if not np.isfinite(G[:,i:i+chunk]).all():raise RuntimeError('Nonfinite inner adjoint')
    return worst

def canonicalize(G,pivots,tile=64):
    """Combine symmetric derivatives of pivot-pivot entries exactly in real arithmetic.
    Keep upper triangular weights; zero the transposed entries. Work in small tiles.
    """
    p=np.asarray(pivots,dtype=np.int64);r=len(p)
    if G.shape[0]!=r or len(set(pivots))!=r:raise ValueError('Invalid adjoint pivot map')
    for i in range(0,r,tile):
        a=min(r,i+tile);U=np.array(G[i:a,p[i:a]]);iu,ju=np.triu_indices(a-i,1)
        U[iu,ju]+=U[ju,iu];U[ju,iu]=0.;G[i:a,p[i:a]]=U
        for j in range(a,r,tile):
            b=min(r,j+tile);u=np.array(G[i:a,p[j:b]]);v=np.array(G[j:b,p[i:a]])
            G[i:a,p[j:b]]=u+v.T;G[j:b,p[i:a]]=0.
    return r*(r-1)//2

def controlled_adjoint(f,P,ax,G,res,tile,mode='reverse'):
    if mode not in ('reverse','inner','auto'):raise ValueError('Unknown adjoint mode')
    r=len(f.pivots);n=G.shape[1];rc=None;reason=None;use=False;solve_residual=None
    if mode!='reverse' and r:
        # R19 implementation: dense r*r work plus original records and tiles.
        need=8*(7*r*r+8*r*min(n,256));base=getattr(f,'record_memory',0)+8*(8*tile*n+60*f.n*f.n)
        if need+base>res.limit:reason='memory guard'
        else:
            try:
                rc=condition(f.blocks,f.pivots)
                # Conservative guard, not a forward error proof for gradients.
                if rc<1e-5:reason='triangular reciprocal condition below 1e-5'
                else:use=True
            except (ValueError,np.linalg.LinAlgError) as e:reason=str(e)
    initial_adjoint(f,P,ax,G,res)
    if use:
        try:solve_residual=checked_inner(f.blocks,f.pivots,G,256)
        except (ValueError,RuntimeError,np.linalg.LinAlgError,FloatingPointError,MemoryError) as e:
            reason='inner failure: '+str(e);use=False;initial_adjoint(f,P,ax,G,res)
    if not use:reverse_blocks(f.blocks,f.pivots,G,tile,res)
    duplicates=canonicalize(G,f.pivots)
    info=dict(requested=mode,used='inner' if use else 'reverse',rcond=rc,solve_residual=solve_residual,fallback=reason,symmetric_duplicates_removed=duplicates)
    emit(res,'CHOLESKY_ADJOINT_POLICY',**info);return info
