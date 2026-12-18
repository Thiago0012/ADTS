"""Reclassify a nonterminal stationary iterate only if its full stencil exists."""
from pathlib import Path
import os,sys,numpy as np,json
root=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(root/'research/im01'))
from run import native,Session,Policy,KEYS,save_json,ResumeOracle
def recertify(case):
    p=Path(os.environ['LAB'])/'raw'/case
    f=p/'effective.inp'
    low=[]
    for path in (p/'checkpoint').glob('*.json'):
        if path.name.endswith('.scf.json'):continue
        a=json.loads(path.read_text())
        if np.linalg.norm(a['g'])<1.e-5:low.append((np.linalg.norm(a['g']),a['key'],a['x']))
    norm,key,x=min(low)
    dest=p.parent/f'review_{case}_{key[:10]}'
    dest.mkdir(exist_ok=True)
    d=native.driver.parse(f);native.Oracle.resolve_profile(d)
    els=d['elements']
    prior=json.loads((p/'policy.json').read_text())
    res=native.driver.JobResources(d['memory_mib'],dest,d['block'])
    cfg={k:d[k] for k in KEYS}
    if 'scf_residual_tol' in prior['options']:cfg['scf_residual_tol']=prior['options']['scf_residual_tol']
    cfg.update(name=d['basis'],grid=tuple(d['grid']),res=res,initial_geometry=np.array(d['geometry']))
    rep=native.Report(dest,'run',els,False,'NORMAL')
    try:
        o=ResumeOracle(els,cfg,dest,d['budget'],rep);o.sources([p],True)
        s=Session(o,np.array([native.driver.MASS[e] for e in els]),Policy(**prior['policy']),d['budget'])
        c=s.certify(np.array(x))
        assert o.calls==0
        print(case,key[:10],norm,c['kind'],c['frequencies_cm1'])
        save_json(dest/'classification.json',dict(certificate=c,accounting=s.accounting(),source=case,key=key))
    finally:rep.close()
if __name__=='__main__':recertify(sys.argv[1])
