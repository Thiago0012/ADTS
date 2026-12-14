"""R27 candidate dispatcher: existing R24 methods and bounded LC reference."""
from engine_r24 import scf as old_scf
from gradient_r24 import gradient as old_gradient
from engine_r26 import scf as lc_scf,model
from gradient_r26 import gradient as lc_gradient
from dispersion_r24 import specification as old_spec

def specification(method,ax=.25,dispersion='none',dispersion_s6=None,dispersion_atm=False,omega=.3):
 if method!='lc-lda-pbec':return old_spec(method,ax,dispersion,dispersion_s6,dispersion_atm)
 if dispersion!='none' or dispersion_s6 is not None or dispersion_atm:raise ValueError('LC reference does not support dispersion')
 return model(method,ax,omega)

def scf(els,x,charge=0,mult=1,name='sto-3g',method='hf',*,dispersion='none',dispersion_s6=None,dispersion_atm=False,**kw):
 if method!='lc-lda-pbec':return old_scf(els,x,charge,mult,name,method,dispersion=dispersion,dispersion_s6=dispersion_s6,dispersion_atm=dispersion_atm,**kw)
 specification(method,kw.get('ax',.25),dispersion,dispersion_s6,dispersion_atm,kw.get('omega',.3))
 return lc_scf(els,x,charge,mult,name,method,**kw)

def gradient(els,x,charge=0,mult=1,name='sto-3g',method='pbe0',on_scf=None,*,dispersion='none',dispersion_s6=None,dispersion_atm=False,**kw):
 if method!='lc-lda-pbec':return old_gradient(els,x,charge,mult,name,method,on_scf=on_scf,dispersion=dispersion,dispersion_s6=dispersion_s6,dispersion_atm=dispersion_atm,**kw)
 specification(method,kw.get('ax',.25),dispersion,dispersion_s6,dispersion_atm,kw.get('omega',.3))
 return lc_gradient(els,x,charge,mult,name,method,on_scf=on_scf,**kw)
