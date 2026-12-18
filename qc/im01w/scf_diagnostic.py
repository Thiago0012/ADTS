"""Read-only instrumentation of two failed SCFs. No candidate enters a checkpoint."""
from pathlib import Path
import sys,os,json,numpy as np
from scipy.linalg import eigh
root=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(root/'research/im01'))
from run import main,save_json
import engine_r28
from numpy.linalg import norm
case=sys.argv[1];raw=Path(os.environ['LAB'])/'raw'
p=raw/(case+'_diagnostic')
src=Path(engine_r28.__file__).read_text().splitlines()
line=next(i for i,t in enumerate(src,1) if 'and r<scf_residual_tol' in t)
observations=[]
def probe(frame,event,arg):
    if event=='line' and frame.f_lineno==line:
        d=frame.f_locals
        if d['it'] in [32,80,159,160]:
            F,S,X,P,N=(d[k] for k in ('F','S','X','P','na'))
            A=X.T@F[0]@X
            row=dict(it=d['it'],E=d['E'],r=d['r'],F_skew=norm(F[0]-F[0].T),orth_defect=norm(X.T@S@X-np.eye(len(S))),
                     S_min=np.linalg.eigvalsh(S).min(),sym_residual=norm(d['err']+d['err'].transpose(0,2,1)),
                     idem=norm(P[0]@S@P[0]-P[0]),surface=d['solv_meta']['surface_residual'],fixed_F={})
            for solver in ['evr','evd','ev']:
                w,U=eigh(A,driver=solver)
                C=X@U[:,:N];q=C@C.T
                row['fixed_F'][solver]=dict(orb=norm(A@U-U*w),delta_P=norm(q-P[0]),gap=w[N]-w[N-1],
                      residual=np.sqrt(2.)*norm(X.T@(F[0]@q@S-S@q@F[0])@X))
            observations.append(row)
    return probe
def hook(frame,event,arg):
    if frame.f_code is engine_r28.scf.__code__:return probe
sys.argv=['adts-im01',str(root/f'qc/im01w/inputs/{case}.inp'),'--out',str(p),'--resume-from',str(raw/case)]
if case=='SiH2O_path':sys.argv+=['--from-ts',str(raw/'SiH2O_nonplanar/ts.json')]
sys.settrace(hook)
try:main()
except RuntimeError as e:
    if 'SCF failed residual' not in str(e):raise
finally:
    sys.settrace(None)
    save_json(p/'diagnosis.json',observations)
