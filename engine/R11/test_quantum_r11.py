import bootstrap_r11
import numpy as np,json,time,traceback
from gradient_r11 import gradient
from engine_r11 import scf
from engine_r9 import scf as oldscf
from resources_r7 import Resources
from pathlib import Path
rng=np.random.default_rng(81);res=Resources(850,'scratch',64);out={}
for name,els,x,ch,b in [('water',['O','H','H'],[[0,0,0],[1.43,0,1.1],[-1.43,0,1.1]],0,'sto-3g'),('OHminus',['O','H'],[[0,0,0],[0,0,1.85]],-1,'6-31+g(d,p)-6d'),('SiH4',['Si','H','H','H','H'],np.array([[0,0,0],[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])*1.62,0,'sto-3g')]:
 t=time.monotonic();x=np.array(x,float);kw=dict(grid=(18,8,16),res=res,dielectric=78.4,surface_n=50,chol_tol=1e-9);print('BEGIN',name,flush=True)
 try:
  old=oldscf(els,x,ch,1,b,'pbe0',**kw);new=scf(els,x,ch,1,b,'pbe0',**kw);rec=dict(old_E=old['E'],new_E=new['E'],delta_E=new['E']-old['E']);out[name]=rec;Path('quantum_tests.json').write_text(json.dumps(out,indent=2));print(name,'regression',rec,flush=True)
  if name=='SiH4':continue
  kw.update(surface_gamma=.00008,radii={'O':1.56,'H':1.22},surface_scheme='lebedev');r,g=gradient(els,x,ch,1,b,'pbe0',**kw);v=rng.normal(size=x.shape);v/=np.linalg.norm(v);fd=[]
  for h in (.001,.0005):
   a=scf(els,x+h*v,ch,1,b,'pbe0',**kw);bb=scf(els,x-h*v,ch,1,b,'pbe0',**kw);fd.append((a['E']-bb['E'])/(2*h))
  rec.update(test_E=r['E'],analytic=float(np.sum(g*v)),fd=fd,error=abs(fd[-1]-np.sum(g*v)),force_sum=float(np.linalg.norm(g.sum(0))),nonpolar=r['solvation_nonpolar'],electrostatic=r['solvation_electrostatic'],seconds=time.monotonic()-t);print(name,rec,flush=True)
 except Exception as e:out.setdefault(name,{})['error_message']=repr(e);traceback.print_exc()
 Path('quantum_tests.json').write_text(json.dumps(out,indent=2))
