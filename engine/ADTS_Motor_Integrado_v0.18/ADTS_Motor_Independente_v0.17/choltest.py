import json,time,numpy as np
from engine import scf
from pathlib import Path
x=np.array([[0,0,0],[1.81,.1,0],[-.42,1.75,.15]])
out={}
for el,x,ba,me in [(['O','H','H'],x,'sto-3g','hf'),(['O','H','H'],x,'6-31g','mp2'),(['O','H','H'],x,'6-31g(d,p)-6d','hf')]:
 t=time.time();a=scf(el,x,name=ba,method=me);b=scf(el,x,name=ba,method=me,eri='chol',chol_tol=1e-8);key=ba+'_'+me;out[key]=dict(dense=a,chol=b,error=abs(a['E']-b['E']),seconds=time.time()-t);print(key,out[key],flush=True);Path('choltest.json').write_text(json.dumps(out,indent=2))
