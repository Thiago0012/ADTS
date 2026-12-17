"""Read-only historical diagnosis. The model is never a Q01 certificate."""
from common import *
from optts_metric_r314 import Wilson,metric,tr,complement,schur
from optts_r314 import spectral_step
from replay import silicon
import replay
from collections import Counter

def prefix():
    s=read(old/'ref/SiC/data.json');pid=s['protocol'];x=np.array(s['x']);m=np.array(s['m'])
    hist=s['policies']['Q02c']['epochs'][0]
    path=[]
    def record(z):
        k=key(pid,z)
        for label in ['Si','SiC']:
            f=old/f'ref/{label}/checkpoint/{k}.json'
            if not f.exists():continue
            a=read(f);cs=a.pop('checksum')
            assert cs==ident(a) and a['protocol']==pid and np.array_equal(z,a['x']) and a['key']==k
            break
        else:raise KeyError(k)
        e=a['electronic'];meta=e['eri_meta']
        path.append(dict(k=k,checksum=cs,E=a['E'],z=z.copy(),g=a['g'],rank=meta['rank'],
            pivot=ident(meta['pivots']),pivots=meta['pivots'],gap=min(e['scf_control']['orbital_gaps_Eh']),residual=e['residual']))
        return a['E'],np.array(a['g'])
    o=Oracle(record,budget=45)
    with threadpool_limits(limits=2):
        r=molecular_refine(o,x,m,settings=Settings(gtol=1e-5,ctol=1e-6,h=.003,radius=.08,maxiter=60,maxdist=4.),min_pair_bohr=.35)
    a=r['epochs'][0];B=a['curvature_model'];Q=chart(x,m).Q
    assert len(path)==45 and a['models'][1]['usable'] and a['models'][1]['promoted_pairs']==8
    assert jsonable(a['models'])==hist['models'][:2] and np.array_equal(Q,hist['chart_Q'])
    assert np.array_equal(x,r['x']) and not r['success']
    rows=Wilson(x,['Si']+['O','H']*4).rows(x,Q)
    _,J,k,labs=rows
    groups=[]
    for t,i,j,*rest in labs:
        if t=='bond':t='SiO' if i==0 else 'OH'
        if t=='angle':t='OSiO' if j==0 else 'SiOH'
        if t in ('cos','sin'):t='torsion'
        groups.append(t)
    g=Q.T@np.array(path[0]['g']).ravel()
    w,V=np.linalg.eigh(B)
    pn=np.linalg.solve(B,-g)
    W,info=metric(B,rows)
    p,trinfo=tr(B,g,W,.08)
    p0,mu=spectral_step(w,V,g,.08)
    d0=hist['history'][2]
    assert norm(p0-d0['step_effective'])<1e-11
    modes=[]
    for lam,v in zip(w,V.T):
        a=J@v;share=k*a*a
        modes.append(dict(eigenvalue=lam,g=v@g,Newton=-(v@g)/lam,
            weighted_share={u:sum(share[np.array(groups)==u])/sum(share) for u in sorted(set(groups))},
            leaders=[dict(label=labs[i],slope=a[i]) for i in np.argsort(-abs(a))[:5]]))
    details=[]
    for b in hist['history'][:4]:
        p1=np.array(b['step_effective'])
        z=x+(Q@p1).reshape(-1,3)
        _,G=record(z)
        graph=Wilson(z,['Si']+['O','H']*4)
        y=Q.T@G.ravel()-g
        err=y-B@p1
        details.append(dict(iteration=b['iteration'],accepted=b['accepted'],ratio=b['ratio'],step=p1,
            model_norm=norm(B@p1),actual=norm(y),defect_vs_completed=norm(err),
            defect_stiff_fraction=norm(V[:,w>.01].T@err)/norm(err),
            energy_error=path[-1]['E']-path[0]['E']-g@p1-.5*p1@B@p1,
            chart_overlap=np.linalg.svd(Q.T@(np.repeat(m,3)[:,None]*chart(z,m).Q),compute_uv=False)[-1],
            same_graph=graph.rows(z,Q)[3]==labs))
    def atom(d):return norm((Q@d).reshape(-1,3),axis=1).max()
    stats=dict(neg=int(sum(w< -1e-6)),min_w=w[0],gap=w[1]-w[0],min_abs=min(abs(w)),norm_gq=norm(g),
               norm_gR=norm(path[0]['g']),cond_B=np.linalg.cond(B),cond_A=trinfo['condition'],
               norm_Newton=norm(pn),max_atom_Newton=atom(pn),cut_atom=max(0,1-.20/atom(pn)),
               cut_radius=max(0,1-.08/norm(pn)),Q02_step=norm(p0),metric_step=norm(p),
               max_rank=max(b['rank'] for b in path),min_rank=min(b['rank'] for b in path),
               pivots_distinct=len(set(b['pivot'] for b in path)),
               max_pivot_set_change=max(len(set(b['pivots'])^set(path[0]['pivots'])) for b in path),
               gap_SCF=min(b['gap'] for b in path),max_residual=max(b['residual'] for b in path))
    return dict(protocol=pid,x=x,m=m,B=B,Q=Q,g=g,modes=modes,W=W,metric=info,p=p,tr=trinfo,stats=stats,
        probes=hist['models'][:2],records=path,first_trials=details,geometry_labels=labs)
if __name__=='__main__':
    replay.raw=old
    d=prefix()
    d['exact_replay']={k:silicon(k) for k in ('Q02c','Q02d')}
    print(d['stats'])
    print(d['modes'][0]);print(d['modes'][1])
    print([a['defect_stiff_fraction'] for a in d['first_trials']])
    save_json(raw/'G3/diagnosis.json',d)
