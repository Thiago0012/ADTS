import json,time,numpy as np
from engine import scf
from lda import pbe_density,pbe_partials
from scipy.spatial.transform import Rotation
from pathlib import Path
out={};save=lambda:Path('extra.json').write_text(json.dumps(out,indent=2))
rho=np.logspace(-5,3,100);sigma=rho**(8/3)*np.logspace(-2,2,100);e,dr,ds=pbe_partials(rho,sigma);h=1e-25;dr0=np.imag(pbe_density(rho+1j*h,sigma))/h;ds0=np.imag(pbe_density(rho,sigma+1j*h))/h;out['pbe_partials']=dict(max_e=float(np.max(abs(e-pbe_density(rho,sigma)))),max_dr=float(np.max(abs(dr-dr0))),max_ds_relative=float(np.max(abs(ds-ds0)/(1+abs(ds0)))));save();print(out,flush=True)
x=np.array([[0,0,0],[1.81,.1,0],[-.42,1.75,.15]])
for key,el,xx,ba,me,ch,m,grid in [('water_pbe',['O','H','H'],x,'6-31g(d,p)-6d','pbe',0,1,(40,12,24)),('water_pbe_fine',['O','H','H'],x,'6-31g(d,p)-6d','pbe',0,1,(65,20,40)),('water_pbe_rot',['O','H','H'],x@Rotation.from_rotvec([.4,.7,-.2]).as_matrix().T,'6-31g(d,p)-6d','pbe',0,1,(65,20,40)),('SiH4_polar',['Si']+['H']*4,np.vstack([[0,0,0],np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])*2.8/np.sqrt(3)]),'6-31g(d,p)-6d','hf',0,1,(40,12,24)),('OH_minus',['O','H'],[[0,0,0],[0,0,1.83]],'6-31+g(d,p)-6d','pbe',-1,1,(55,16,32)),('CH4',['C']+['H']*4,np.vstack([[0,0,0],np.array([[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]])*2.06/np.sqrt(3)]),'sto-3g','hf',0,1,(40,12,24)),('HF',['F','H'],[[0,0,0],[0,0,1.74]],'sto-3g','hf',0,1,(40,12,24)),('HCl',['Cl','H'],[[0,0,0],[0,0,2.41]],'sto-3g','hf',0,1,(40,12,24)),('He',['He'],[[0,0,0]],'sto-3g','hf',0,1,(40,12,24))]:
 t=time.time()
 try:out[key]=scf(el,xx,ch,m,ba,me,grid=grid,eri='chol');out[key]['seconds']=time.time()-t
 except Exception as ex:out[key]={'error':repr(ex)}
 save();print(key,out[key],flush=True)
