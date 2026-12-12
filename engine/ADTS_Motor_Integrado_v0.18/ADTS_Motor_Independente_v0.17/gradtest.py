import time,json,numpy as np
from engine import Oracle
from hf_gradient import gradient
rows=[]
for el,x,m,ba in [(['H','H'],[[0,0,0],[0,0,1.4]],1,'sto-3g'),(['O','H','H'],[[0,0,0],[1.81,.1,0],[-.42,1.75,.15]],1,'sto-3g'),(['O','H'],[[0,0,0],[0,0,1.83]],2,'sto-3g'),(['O','H','H'],[[0,0,0],[1.81,.1,0],[-.42,1.75,.15]],1,'6-31g')]:
 t=time.time();x=np.array(x,float);res,g=gradient(el,x,mult=m,name=ba);o=Oracle(el,mult=m,name=ba);g0=o.gradient(x,.0005);g1=o.gradient(x,.001);err=float(np.max(abs(g-g0)));row=dict(elements=el,base=ba,E=res['E'],analytic=g.tolist(),fd=g0.tolist(),maxerr=err,fd_change=float(np.max(abs(g1-g0))),sum_norm=float(np.linalg.norm(g.sum(0))),seconds=time.time()-t);rows.append(row);print(row,flush=True);json.dump(rows,open('analytic_grad.json','w'),indent=2)
