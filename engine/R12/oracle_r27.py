"""Persistent per-geometry E/g records, and independent SCF-only evidence."""
import hashlib,json,importlib.metadata
from pathlib import Path
from energy_r27 import specification
import numpy as np
from search_r9 import dump,ident
from energy_r27 import gradient
from energy_r27 import scf
from memory_r18 import PersistentMemory
from pivots_r20 import anchor
ROOT=Path(__file__).resolve().parent.parent
class Oracle:
    def __init__(self,els,settings,root,budget,report):
        self.els=els;self.root=Path(root);self.cache=self.root/'checkpoint';self.cache.mkdir(exist_ok=True);self.cfg=dict(settings);self.res=self.cfg.pop('res');self.budget=budget;self.calls=0;self.reused=0;self.report=report;self.memo={}
        code={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(ROOT.rglob('*.py')) if '__pycache__' not in p.parts}
        self.pid=ident(dict(elements=els,config=self.cfg,energy_model=specification(self.cfg['method'],self.cfg['ax'],self.cfg['dispersion'],self.cfg['dispersion_s6'],self.cfg['dispersion_atm'],self.cfg['omega']),code=code,versions={p:importlib.metadata.version(p) for p in ('numpy','scipy','numba')}))
        self.orbitals=PersistentMemory(self.root/'orbitals',self.pid)
    def event(self,*a,**kw):self.report.event(*a,**kw)
    def sample(self,*a):self.report.sample(*a)
    def network_update(self,r):self.report.network(r)
    def optimization_cycle(self,*a):self.report.opt(*a)
    def key(self,x):return hashlib.sha256(self.pid.encode()+np.ascontiguousarray(x,dtype='<f8').tobytes()).hexdigest()
    def save_scf(self,k,x,out):
        a=dict(key=k,protocol=self.pid,x=x.tolist(),E=out['E'],electronic=out,stage='SCF_CONVERGED')
        dump(self.cache/(k+'.scf.json'),dict(a,checksum=ident(a)));self.report.scf(k,x,out)
        dump(self.report.folder/(self.report.stem+'.last_pivots.json'),anchor(self.els,self.cfg['name'],x,out['eri_meta']))
    def eg(self,x):
        x=np.ascontiguousarray(x,dtype='<f8');k=self.key(x);p=self.cache/(k+'.json')
        if k in self.memo:return self.memo[k]
        if p.exists():
            a=json.loads(p.read_text());ck=a.pop('checksum');
            if ck!=ident(a) or a['key']!=k or a['protocol']!=self.pid or not np.array_equal(a['x'],x):raise RuntimeError('Invalid checkpoint')
            e,g=a['E'],np.array(a['g']);self.reused+=1;self.event('CHECKPOINT_REUSED',evaluation=k,E_Eh=e);self.report.gradient_detail(k,x,a['electronic'],g,source='checkpoint')
        else:
            if self.calls>=self.budget:raise RuntimeError('New evaluation budget exhausted')
            self.calls+=1;self.event('EVALUATION_BEGIN',number=self.calls,evaluation=k,task='ENGRAD')
            if (self.cache/(k+'.scf.json')).exists():self.event('SCF_ONLY_CHECKPOINT',action='recompute SCF; no gradient cached',evaluation=k)
            out,g=gradient(self.els,x,res=self.res,on_scf=lambda r,P:self.save_scf(k,x,r),orbital_seed=self.orbitals.nearest(x),on_orbitals=self.orbitals.remember,**self.cfg);e=out['E'];a=dict(key=k,protocol=self.pid,x=x.tolist(),E=e,g=g.tolist(),electronic=out)
            if not np.isfinite(e) or not np.isfinite(g).all():raise RuntimeError('Nonfinite energy/gradient')
            dump(p,dict(a,checksum=ident(a)));self.report.gradient_detail(k,x,out,g);self.report.gradient(k,e,g,x)
        self.memo[k]=(e,g);return e,g
    def energy(self,x):
        x=np.ascontiguousarray(x,dtype='<f8');k=self.key(x);p=self.cache/(k+'.scf.json')
        if p.exists():
            a=json.loads(p.read_text());ck=a.pop('checksum')
            if ck!=ident(a) or a['key']!=k or a['protocol']!=self.pid or not np.array_equal(a['x'],x):raise RuntimeError('Invalid SCF checkpoint')
            self.reused+=1;self.event('SCF_CHECKPOINT_REUSED',evaluation=k,E_Eh=a['E']);self.report.scf_detail(k,x,a['electronic']);return a['electronic']
        if self.calls>=self.budget:raise RuntimeError('New evaluation budget exhausted')
        self.calls+=1;self.event('EVALUATION_BEGIN',number=self.calls,evaluation=k,task='SP');r=scf(self.els,x,res=self.res,orbital_seed=self.orbitals.nearest(x),on_orbitals=self.orbitals.remember,**self.cfg);self.save_scf(k,x,r);return r
