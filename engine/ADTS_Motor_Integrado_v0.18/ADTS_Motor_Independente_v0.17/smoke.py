import json,time,numpy as np
from engine import scf
r=.96/.529177210903;t=np.deg2rad(104.5);water=np.array([[0.,0,0],[r,0,0],[r*np.cos(t),r*np.sin(t),0]])
rows=[]
for el,x,ch,m,ba,me in [(['H','H'],[[0,0,0],[0,0,1.4]],0,1,'sto-3g','hf'),(['O','H','H'],water,0,1,'sto-3g','hf'),(['O','H','H'],water,0,1,'sto-3g','mp2'),(['O','H','H'],water,0,1,'sto-3g','lda'),(['O','H','H'],water,0,1,'6-31g','hf'),(['O','H','H'],water,0,1,'6-31g','mp2'),(['O','H'],[[0,0,0],[0,0,1.83]],0,2,'sto-3g','hf'),(['Si','H','H','H','H'],np.vstack([[0,0,0],np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])*2.8/np.sqrt(3)]),0,1,'sto-3g','hf'),(['Na','H'],[[0,0,0],[0,0,3.57]],0,1,'sto-3g','hf'),(['Al','H','H','H'],[[0,0,0],[3,0,0],[-1.5,2.598076,0],[-1.5,-2.598076,0]],0,1,'sto-3g','hf')]:
 start=time.time()
 try:out=scf(el,x,ch,m,ba,me);print(el,ba,me,out,'time',time.time()-start,flush=True);rows.append(dict(elements=el,x=np.asarray(x).tolist(),**out,seconds=time.time()-start))
 except Exception as e:print('FAIL',el,ba,me,repr(e),flush=True);rows.append(dict(elements=el,method=me,basis=ba,error=repr(e)))
 json.dump(rows,open('smoke.json','w'),indent=2)
