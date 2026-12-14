"""Geometry-only audit of archived private structures. Not quantum validation."""
import bootstrap_r12
import json,numpy as np
from pathlib import Path
from input_r21 import read_xyz
from adts_el import MASS
from search_r9 import chart
from internals_r22 import metric,internal_rows,PairDescriptor
from scipy.spatial.transform import Rotation

def main():
 p=Path(__file__).resolve().parents[1]/'R7_base/examples/routes';els,a=read_xyz(p/'C_TS1_R.xyz');e,b=read_xyz(p/'C_TS1_T.xyz');ee,c=read_xyz(p/'C_TS1_P.xyz');assert els==e==ee;m=np.array([MASS[e] for e in els]);rng=np.random.default_rng(220);R=Rotation.from_rotvec([.8,.1,-.3]).as_matrix();T=np.kron(np.eye(len(a)),R);res=[]
 for label,x in [('RC',a),('RC_TS_mid',(a+b)/2),('TS1_reference',b),('TS_PC_mid',(b+c)/2),('PC',c)]:
  Q,*_=chart(x,m);B,w,k,v=internal_rows(x,Q,els,True);d=Q.shape[1];z=rng.normal(size=d);z/=np.linalg.norm(z);dx=(Q@z).reshape(x.shape)*1e-5;bp=internal_rows(x+dx,Q,els,True);bm=internal_rows(x-dx,Q,els,True);assert bp[2]==bm[2]==k;err=np.max(abs((bp[3]-bm[3])/2e-5-B@z));H,info=metric(x,Q,els);Hr,_=metric(x@R.T+np.array([3.,1.,2.]),T@Q,els);rot=np.max(abs(H-Hr));assert err<1e-7 and rot<1e-12 and d==45 and info['rank']==45;res.append(dict(label=label,dimension=d,metric=info,directional_fd_error=float(err),rotation_error=float(rot),condition=float(np.linalg.cond(H))))
 print(json.dumps(res,indent=2))
if __name__=='__main__':main()
