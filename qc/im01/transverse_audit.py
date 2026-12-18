"""Complete projected transverse spectrum, both stencil sizes, raw tangents."""
from native_cases import *
from irc_r314 import MassOracle
from optts_r314 import full_hessian
import laboratory
laboratory.lab=raw/'transfer'
def probes(tag,targets):
    src=raw/'transfer'/tag
    d0=read(src/'data.json')
    b=d0['result']['irc']
    def act(d,s,x):
        assert s.pid==d0['pid']
        d.update(probes=[],status='partial_audit')
        x0=np.array(b['origin_bohr'])
        o=MassOracle(s,x0,s.m,s.policy.rigid_tol)
        for t in b['branches'][:2]:
            for target in targets:
                f=min(t['path'],key=lambda y:abs(target-y['arc']))
                q=np.array(f['q']);e,g=o.eg(q)
                assert e==f['E'] and np.array_equal(g,f['gradient_mw'])
                U=o.transverse_basis(q,-g/norm(g))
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
                d['probes'].append(dict(target=target,arc=f['arc'],sign=t['sign'],level=t['level'],q=q,E=e,
                     gradient=g,U=U,stencils=mats,delta=delta,alert=alert))
                print('probe',tag,t['level'],f['arc'],mats[1]['w'][0],delta,alert,flush=True)
        d['status']='transverse_review' if any(x['alert'] for x in d['probes']) else 'no_alert_sampled'
    out='transfer/'+tag+'_spectrum'
    if not (raw/out/'data.json').exists():
        run(out,(src/'job.inp').read_text(),Policy(**d0['policy']),225,act,[src/'checkpoint'])
if __name__=='__main__':
    for tag in ['SiH2O_bdf','SiH2O_resume']:
        probes(tag,[1.60,2.0747,2.32,2.484,2.86])
