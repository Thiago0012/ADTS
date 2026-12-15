"""Validated persistent E/g records, with provenance and fail-closed cache reuse."""
import json
from pathlib import Path
import numpy as np
from oracle_r27 import Oracle as Previous
from contract_r28 import geometry,validate_electronic,validate_gradient
from basis_r7 import Z
from energy_r28 import gradient,scf,specification
from search_r9 import dump,ident

class Oracle(Previous):
    def __init__(self,els,settings,root,budget,report):
        super().__init__(els,settings,root,budget,report)
        self.ne=sum(Z[e] for e in els)-self.cfg['charge']
        self.spec=specification(self.cfg['method'],self.cfg['ax'],self.cfg['dispersion'],self.cfg['dispersion_s6'],self.cfg['dispersion_atm'],self.cfg['omega'])
    def _record(self,p,k,x):
        a=json.loads(p.read_text());ck=a.pop('checksum')
        if ck!=ident(a) or a['key']!=k or a['protocol']!=self.pid or not np.array_equal(a['x'],x):raise RuntimeError('Invalid checkpoint identity/checksum')
        if a['E']!=a['electronic']['E']:raise RuntimeError('Checkpoint energy mismatch')
        return a
    def save_scf(self,k,x,out):
        validate_electronic(out,self.ne,self.spec)
        super().save_scf(k,x,out)
    def eg(self,x):
        x=geometry(x,len(self.els));k=self.key(x);p=self.cache/(k+'.json')
        if k in self.memo:
            e,g=self.memo[k];return e,g.copy()
        if p.exists():
            a=self._record(p,k,x);e,g=validate_gradient(a['electronic'],a['g'],x.shape,self.ne,self.spec);self.reused+=1
            self.event('CHECKPOINT_REUSED',evaluation=k,E_Eh=e);self.report.gradient_detail(k,x,a['electronic'],g,source='checkpoint');self.report.gradient(k,e,g,x)
        else:
            if self.calls>=self.budget:raise RuntimeError('New evaluation budget exhausted')
            self.calls+=1;self.event('EVALUATION_BEGIN',number=self.calls,evaluation=k,task='ENGRAD')
            out,g=gradient(self.els,x,res=self.res,on_scf=lambda r,P:self.save_scf(k,x,r),orbital_seed=self.orbitals.nearest(x),on_orbitals=self.orbitals.remember,**self.cfg)
            e,g=validate_gradient(out,g,x.shape,self.ne,self.spec);a=dict(key=k,protocol=self.pid,x=x.tolist(),E=e,g=g.tolist(),electronic=out)
            dump(p,dict(a,checksum=ident(a)));self.report.gradient_detail(k,x,out,g);self.report.gradient(k,e,g,x)
        self.memo[k]=(e,g.copy());return e,g.copy()
    def energy(self,x):
        x=geometry(x,len(self.els));k=self.key(x);p=self.cache/(k+'.scf.json')
        if p.exists():
            a=self._record(p,k,x);validate_electronic(a['electronic'],self.ne,self.spec);self.reused+=1;self.event('SCF_CHECKPOINT_REUSED',evaluation=k,E_Eh=a['E']);self.report.scf(k,x,a['electronic']);return a['electronic']
        if self.calls>=self.budget:raise RuntimeError('New evaluation budget exhausted')
        self.calls+=1;self.event('EVALUATION_BEGIN',number=self.calls,evaluation=k,task='SP')
        r=scf(self.els,x,res=self.res,orbital_seed=self.orbitals.nearest(x),on_orbitals=self.orbitals.remember,**self.cfg);self.save_scf(k,x,r);return r
