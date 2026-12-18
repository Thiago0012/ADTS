"""Full complement at the flagged arc and nearest fine path point. EVD tree only."""
from pathlib import Path
import os,sys,json,numpy as np
from numpy.linalg import norm
lab=Path(os.environ['LAB'])
sys.path.insert(0,str(lab/'evd/research/im01'))
from run import ResumeOracle,native,Session,KEYS,Policy,save_json
from irc_r314 import MassOracle
from optts_r314 import full_hessian
src=lab/'raw/SiH2O_evd_path'
path=lab/'raw/SiH2O_review'
path.mkdir(exist_ok=True)
b=json.loads((src/'result.json').read_text())['irc']
policy=json.loads((src/'policy.json').read_text())
d=native.driver.parse(src/'effective.inp');native.Oracle.resolve_profile(d)
res=native.driver.JobResources(d['memory_mib'],path,d['block'])
els=d['elements']
cfg={k:d[k] for k in KEYS}
cfg.update(name=d['basis'],grid=tuple(d['grid']),res=res,initial_geometry=np.array(d['geometry']),
           scf_residual_tol=policy['options']['scf_residual_tol'])
rep=native.Report(path,'run',els,False,'NORMAL');res.reporter=rep.event
native.driver.set_num_threads(1)
try:
    n=ResumeOracle(els,cfg,path,42,rep);n.sources([src],False)
    s=Session(n,np.array([native.driver.MASS[e] for e in els]),Policy(**policy['policy']),42)
    assert s.pid==policy['pid']
    o=MassOracle(s,np.array(b['origin_bohr']),s.m,s.policy.rigid_tol)
    warnings=[a for t in b['branches'] for a in t['warnings'] if a['warning']]
    assert len(warnings)==1
    target=warnings[0]['arc']
    out=dict(pid=s.pid,status='partial',target=target,probes=[])
    with native.driver.threadpool_limits(limits=1):
        for t in b['branches'][:2]:
            assert t['sign']==-1
            f=min(t['path'],key=lambda y:abs(y['arc']-target))
            q=np.array(f['q']);e,g=o.eg(q)
            assert e==f['E'] and np.array_equal(g,f['gradient_mw'])
            U=o.transverse_basis(q,-g/norm(g));assert U.shape[1]==5
            class Projected:
                @staticmethod
                def eg(z):
                    E,G=o.eg(q+U@z)
                    return E,U.T@G
            mats=[]
            for h in (.003,.003/np.sqrt(2.)):
                B,asym=full_hessian(Projected(),np.zeros(U.shape[1]),h)
                mats.append(dict(h=h,B=B,asym=asym,w=np.linalg.eigvalsh(B)))
            delta=norm(mats[0]['B']-mats[1]['B'],2)
            alert=max(m['w'][0] for m in mats)+max(1.e-6,2*delta)<0.
            out['probes'].append(dict(level=t['level'],arc=f['arc'],E=e,q=q,g=g,U=U,matrices=mats,delta=delta,alert=alert))
            print(t['level'],f['arc'],mats[-1]['w'][0],delta,alert,flush=True)
            save_json(path/'probe.json',out)
        out.update(status='transverse_review' if any(row['alert'] for row in out['probes']) else 'no_alert_sampled',accounting=s.accounting())
        save_json(path/'probe.json',out)
finally:rep.close()
