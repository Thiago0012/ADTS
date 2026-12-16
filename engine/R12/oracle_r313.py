"""Experimental water-only frame integration against R31.2 oracle contract.
Gas-phase, OPTTS and ERI implementation unchanged. Fixed pivots and screened
analytic derivatives are rejected in frame mode pending separate qualification.
"""
import numpy as np
from oracle_r312 import Oracle as Base
from frame_r313 import MolecularFrame, transport_gradient
from contract_r30 import geometry,validate_electronic,validate_gradient
from energy_r28 import gradient,scf
from search_r9 import dump,ident
from memory_r18 import PersistentMemory

class Oracle(Base):
    uses_initial_geometry=True
    def choose_frame(self, els, initial):
        return MolecularFrame.choose(initial)

    def __init__(self,els,settings,root,budget,report):
        cfg=dict(settings);initial=cfg.pop('initial_geometry')
        super().__init__(els,cfg,root,budget,report)
        self.frame=None
        if cfg.get('dielectric') is not None:
            if not np.isclose(cfg['dielectric'],78.4,atol=1e-10,rtol=0):
                raise ValueError('R313 experimental frame qualification restricted to Water (epsilon=78.4)')
            if cfg.get('fixed_pivots') is not None or cfg.get('derivative_budget',0.)!=0:
                raise ValueError('R313 water frame: fixed pivots and screened derivatives not qualified')
            self.frame=self.choose_frame(els, initial)
            self.pid=ident(dict(parent=self.pid,frame=self.frame.metadata()))
            self.orbitals=PersistentMemory(self.root/'orbitals',self.pid)
    def _annotate(self,out,y):
        out=dict(out);out['molecular_frame']=self.frame.metadata()
        out['electronic_geometry_bohr']=y.tolist()
        out['electronic_coordinate_system']='molecular_frame; reported nuclear gradient is Cartesian lab'
        return out
    def save_scf(self,k,x,out):
        if self.frame is None:return super().save_scf(k,x,out)
        # Preserve R30 checkpoint identity, and do not export a lab-frame pivot
        # anchor whose AO indices actually refer to a different frame.
        validate_electronic(out,self.ne,self.spec)
        a=dict(key=k,protocol=self.pid,x=x.tolist(),E=out['E'],electronic=out,stage='SCF_CONVERGED')
        dump(self.cache/(k+'.scf.json'),dict(a,checksum=ident(a)));self.report.scf(k,x,out)
    def eg(self,x):
        if self.frame is None:return super().eg(x)
        x=geometry(x,len(self.els));y,_=self.frame.evaluate(x);k=self.key(x);p=self.cache/(k+'.json')
        if k in self.memo:
            e,g=self.memo[k];return e,g.copy()
        if p.exists():
            a=self._record(p,k,x);e,g=validate_gradient(a['electronic'],a['g'],x.shape,self.ne,self.spec);self.reused+=1
            self.event('CHECKPOINT_REUSED',evaluation=k,E_Eh=e);self.report.gradient_detail(k,x,a['electronic'],g,source='checkpoint');self.report.gradient(k,e,g,x)
        else:
            if self.calls>=self.budget:raise RuntimeError('New evaluation budget exhausted')
            self.calls+=1;self.event('EVALUATION_BEGIN',number=self.calls,evaluation=k,task='ENGRAD',frame=self.frame.metadata())
            out,g=gradient(self.els,y,res=self.res,on_scf=lambda r,P:self.save_scf(k,x,self._annotate(r,y)),orbital_seed=self.orbitals.nearest(y),on_orbitals=self.orbitals.remember,**self.cfg)
            out,g=transport_gradient(self.frame,x,self._annotate(out,y),g)
            self.event('R313_CARTESIAN_GRADIENT',coordinate_system='original Cartesian',**out['gradient_diagnostics'])
            e,g=validate_gradient(out,g,x.shape,self.ne,self.spec);a=dict(key=k,protocol=self.pid,x=x.tolist(),E=e,g=g.tolist(),electronic=out)
            dump(p,dict(a,checksum=ident(a)));self.report.gradient_detail(k,x,out,g);self.report.gradient(k,e,g,x)
        self.memo[k]=(e,g.copy());return e,g.copy()
    def energy(self,x):
        if self.frame is None:return super().energy(x)
        x=geometry(x,len(self.els));y,_=self.frame.evaluate(x);k=self.key(x);p=self.cache/(k+'.scf.json')
        if p.exists():
            a=self._record(p,k,x);validate_electronic(a['electronic'],self.ne,self.spec);self.reused+=1;self.event('SCF_CHECKPOINT_REUSED',evaluation=k,E_Eh=a['E']);self.report.scf(k,x,a['electronic']);return a['electronic']
        if self.calls>=self.budget:raise RuntimeError('New evaluation budget exhausted')
        self.calls+=1;self.event('EVALUATION_BEGIN',number=self.calls,evaluation=k,task='SP',frame=self.frame.metadata())
        r=scf(self.els,y,res=self.res,orbital_seed=self.orbitals.nearest(y),on_orbitals=self.orbitals.remember,**self.cfg)
        r=self._annotate(r,y);self.save_scf(k,x,r);return r
