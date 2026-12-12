import numpy as np,json,time,glob,hashlib
from engine import scf
from pathlib import Path
root=Path(__file__).resolve().parent/'inputs'; paths=[next(root.glob('02*OptFreq.xyz')),next(root.glob('*P08.xyz')),next(root.glob('01*OptFreq.xyz'))]
rows=[]
for p in paths:
 t=time.time();s=p.read_text().splitlines();a=[l.split() for l in s[2:2+int(s[0])]];el=[r[0] for r in a];x=np.array([r[1:4] for r in a],float)/.529177210903
 try:o=scf(el,x,-1,1,'sto-3g','hf',screen=1e-9);print(p.name,o,'sec',time.time()-t,flush=True);rows.append(dict(file=p.name,sha256=hashlib.sha256(p.read_bytes()).hexdigest(),elements=el,x=x.tolist(),**o,seconds=time.time()-t))
 except Exception as e:print(p.name,repr(e),flush=True);rows.append(dict(file=p.name,error=repr(e)))
 json.dump(rows,open('real.json','w'),indent=2)
