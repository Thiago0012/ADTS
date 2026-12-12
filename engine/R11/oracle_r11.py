import hashlib,json
from pathlib import Path
import numpy as np
from search_r9 import dump,ident
from gradient_r11 import gradient
ROOT=Path(__file__).resolve().parent.parent
class OracleEG:
 def __init__(self,els,settings,root,budget):
  self.els=els;self.root=Path(root);self.root.mkdir(parents=True,exist_ok=True);self.cache=self.root/'checkpoint';self.cache.mkdir(exist_ok=True);self.cfg=dict(settings);self.res=self.cfg.pop('res');self.budget=budget;self.calls=0;self.reused=0
  code={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(ROOT.rglob('*.py')) if '__pycache__' not in p.parts and 'scratch' not in p.parts}
  self.pid=ident(dict(elements=els,config=self.cfg,code=code));self.memo={}
 def eg(self,x):
  x=np.ascontiguousarray(x,dtype='<f8');k=hashlib.sha256(self.pid.encode()+x.tobytes()).hexdigest();p=self.cache/(k+'.json')
  if k in self.memo:return self.memo[k]
  if p.exists():
   a=json.loads(p.read_text());ck=a.pop('checksum');
   if ck!=ident(a) or a['key']!=k or a['protocol']!=self.pid or not np.array_equal(a['x'],x):raise RuntimeError('Invalid checkpoint')
   e,g=a['E'],np.array(a['g']);self.reused+=1
  else:
   if self.calls>=self.budget:raise RuntimeError('New evaluation budget exhausted')
   self.calls+=1;out,g=gradient(self.els,x,res=self.res,**self.cfg);e=out['E'];a=dict(key=k,protocol=self.pid,x=x.tolist(),E=e,g=g.tolist(),electronic=out)
   if not np.isfinite(e) or not np.isfinite(g).all():raise RuntimeError('Nonfinite energy/gradient')
   dump(p,dict(a,checksum=ident(a)))
   with (self.root/'evaluations.out').open('a') as f:f.write(f'{self.calls} E {e:.12f} gradient {np.linalg.norm(g):.8e}\n')
  self.memo[k]=(e,g);return e,g

