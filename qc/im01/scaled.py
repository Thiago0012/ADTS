"""A bounded native four-way launch pilot. Permits no edge in the network."""
from native_cases import *
import laboratory
sys.path.insert(0,str(root/'research/im01'))
from implicit import trace,position_error,MassOracle,launch_curvature
from dataclasses import replace
laboratory.lab=raw/'audit/development'
src=raw/'bridge/SiOH4_center'
def pilot(d,s,start):
    assert s.pid==old['pid']
    x=np.array(old['result']['x'])
    c=s.certify(x)
    s.verify(x,c)
    assert c['kind']=='index1' and position_error(c)<=.00025 and not s.native.calls
    H=c['projected_hessian'];U=s.s[:,None]*c['chart_Q']
    v=U@np.linalg.eigh(H)[1][:,0];v/=norm(v)
    o=MassOracle(s,x,s.m,s.policy.rigid_tol)
    class Reduced:
        @staticmethod
        def eg(q):
            E,g=o.eg(U@q);return E,U.T@g
    cfg=s.policy.irc()
    from launch import select_curvature
    def launch(h):
        u,diag=launch_curvature(Reduced(),np.zeros(len(H)),H,U.T@v,h)
        return U@u,diag
    b,history=select_curvature(launch,cfg,(1,2,4,8))
    d.update(x=x,mode=v,curvature=history,branches=[],edges=[],status='curvature_unresolved')
    print('estimates',history,flush=True)
    if b is None:return
    d['status']='pilot_only'
    for sign in (-1,1):
        for lev in (0,1):
            settings=replace(cfg,max_step=cfg.max_step/2**lev,kick=cfg.kick/2**lev,
                atol=cfg.atol/4**lev,rtol=cfg.rtol/2**lev,monitor_every=0,max_steps=2)
            view=MassOracle(s.view(14),x,s.m,s.policy.rigid_tol)
            r=trace(view,np.zeros_like(v),v,sign,settings,U@H@U.T,b)
            r.update(level=lev)
            for f in r['path']:
                f.update(cartesian_bohr=o.unpack(f['q']))
            d['branches'].append(r)
            print('branch',sign,lev,r['status'],r['arc'],r['accepted'],flush=True)
    d['four_launches']=all(z['accepted']==2 and all(np.diff([f['E'] for f in z['path']])<0) for z in d['branches'])
if __name__=='__main__':
    old=read(src/'data.json')
    if old['success'] and not (raw/'bridge/SiOH4_scaled/data.json').exists():
        policy=Policy(**dict(old['policy'],irc_integrator='trap_exp',monitor_every=12))
        run('bridge/SiOH4_scaled',(src/'job.inp').read_text(),policy,old['logical']+72,pilot,[src/'checkpoint',raw/'bridge/SiOH4_launch/checkpoint'])
