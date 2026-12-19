"""R31.5.3 opt-in portfolio. Q01, BDF2 and endpoint validation remain independent."""
from pathlib import Path
import json
import numpy as np
from numpy.linalg import norm
from advanced import local,controlled,GeometryDomainRejected,BudgetExhausted
from internal_chart import Internal
from freq_r314 import chart
from integrated_r314 import save_json
from optts_r314 import ReducedOracle
from workflow import workflow,packet
from implicit import center

def manifest(path,els,d,task):
    def unique(pairs):
        if len(dict(pairs))!=len(pairs):raise ValueError('duplicate JSON key')
        return dict(pairs)
    m=json.loads(Path(path).read_text(),object_pairs_hook=unique)
    allowed={'schema','atoms','charge','multiplicity','budget','source','goals','product','torsion','fragments','variant','route'}
    if not isinstance(m,dict) or set(m)-allowed or m.get('schema')!='ADTS-Advanced/1':
        raise ValueError('invalid Advanced schema')
    if task not in ('optts','full'):raise ValueError('advanced requires OptTS')
    if any(type(m.get(k))!=int for k in ('charge','multiplicity')):raise ValueError('integer charge and spin required')
    if (m.get('charge'),m.get('multiplicity'))!=(d['charge'],d['mult']):raise ValueError('charge or spin mismatch')
    if type(m.get('budget'))!=int or m['budget']!=d['budget'] or m['budget']<=0:raise ValueError('budget mismatch')
    if m.get('source') not in ('guess','reactant','pair'):raise ValueError('source')
    if m.get('variant','combined') not in ('combined','fifo','memory','recovery','rechart','refined'):raise ValueError('variant')
    atoms=m.get('atoms',[])
    if not isinstance(atoms,list) or len(atoms)!=len(els) or any(not isinstance(a,dict) or set(a)!={'id','element'} for a in atoms):
        raise ValueError('atom map')
    ids=[a['id'] for a in atoms]
    if any(type(i)!=str or not i for i in ids) or len(set(ids))!=len(ids) or [a['element'] for a in atoms]!=list(els):
        raise ValueError('atom identity')
    fragments=m.get('fragments',[ids])
    if not isinstance(fragments,list) or not fragments or any(not isinstance(f,list) or not f or any(type(i)!=str for i in f) for f in fragments) or sorted(sum(fragments,[]))!=sorted(ids):
        raise ValueError('fragment partition')
    if not isinstance(m.get('goals',[]),list):raise ValueError('goals array')
    seen={}
    for g in m.get('goals',[]):
        if not isinstance(g,dict) or set(g)!={'pair','r_bohr','weight'}:raise ValueError('goal fields')
        if not isinstance(g['pair'],list) or len(g['pair'])!=2:raise ValueError('expected two atom IDs')
        i,j=[ids.index(k) for k in g['pair']]
        pair=tuple(sorted((i,j)))
        if i==j or pair in seen or not all(type(g[k]) in (float,int) and np.isfinite(g[k]) for k in ('r_bohr','weight')) or g['r_bohr']<=.35 or g['weight']<=0:
            raise ValueError('invalid or conflicting distances')
        seen[pair]=g['r_bohr']
    for (i,j),rij in seen.items():
        for k in range(len(ids)):
            rik=seen.get(tuple(sorted((i,k))))
            rjk=seen.get(tuple(sorted((j,k))))
            if rik and rjk and .95*rij>1.05*(rik+rjk):raise ValueError('inconsistent distance triangle')
    if ('product' in m)!=(m['source']=='pair'):raise ValueError('product map required exactly for pairs')
    if 'product' in m:
        p=m['product']
        if not isinstance(p,dict) or set(p)!=set(ids) or any(not isinstance(v,list) or any(type(n) not in (int,float) for n in v) for v in p.values()):raise ValueError('product ID mismatch')
        coords=np.array([p[k] for k in ids],float)
        if coords.shape!=(len(els),3) or not np.isfinite(coords).all() or any(norm(x-y)<=.35 for i,x in enumerate(coords) for y in coords[:i]):raise ValueError('product geometry')
    if 'torsion' in m:
        a=m['torsion']
        if 'product' not in m or not isinstance(a,list) or not all(isinstance(i,str) for i in a) or len(els)!=4 or len(a)!=4 or len(set(a))!=4 or not set(a)<=set(ids):raise ValueError('torsion IDs')
    if 'route' in m and ('product' not in m or m['route'] not in ('cartesian','short','long') or (m['route']!='cartesian' and ('torsion' not in m or len(ids)!=4))):raise ValueError('invalid mapped route')
    x=np.asarray(d['geometry'],float)
    from generation import safe
    if x.shape!=(len(ids),3) or not safe(x):raise ValueError('invalid seed geometry')
    return m

def run(s,x,task,m,folder):
    rec=[];candidates=[];controls=[]
    report=dict(task=task,optimizer='Advanced',protocol=s.pid,connected=False,local=False,status='inconclusive',
                classification='INCONCLUSIVE',recovery=rec,candidates=candidates,controls=controls)
    pol=s.policy;variant=m.get('variant','combined')
    rechart=variant=='rechart'
    if rechart:variant='combined'
    try:
        if m['source']=='guess' and not m.get('goals'):
            candidates.append(dict(origin='guess',x=x,mode=None,score=0.,accepted=True))
        else:
            from generation import generate
            generate(s,x,m,candidates)
        queue=[a for a in candidates if a['accepted']]
        if variant!='fifo':queue.sort(key=lambda a:-a['score'])
        if not queue:
            report.update(status='no_eligible_seed')
            return report
        for i,a in enumerate(queue[:3]):
            y=np.asarray(a['x']);ch=chart(y,s.m);Q=ch.Q
            start=s.calls
            cap=min(pol.refine_budget,s.budget-s.calls)
            if cap<=0:raise BudgetExhausted('portfolio')
            if len(queue)>1 and i==0 and cap>=2*(6*Q.shape[1]+18):cap-=6*Q.shape[1]+18
            o=s.view(cap);red=ReducedOracle(o,y,Q)
            v=a.get('mode')
            if v is not None:v=Q.T@(s.s**2*np.asarray(v).ravel())
            def limit(p):
                return p*min(1.,.20/max(1e-20,norm((Q@p).reshape(y.shape),axis=1).max()))
            def retract(z,p):
                # Pure trial generator. Hessian and merit use the realized affine displacement.
                return Internal(red.unpack(z),Q,s.native.els).invert(p)[0]
            def verify(q):
                return s.certify(red.unpack(q),o)
            if cap<2*Q.shape[1]+1 and cap>=8:
                # Insufficient even for a complete initial matrix. Spend the quota
                # on a directional residual model with a held-out HVP and one trial.
                from hess_r314 import residual_probe
                from optts_r314 import spectral_step
                zero=np.zeros(Q.shape[1])
                E,g=controlled(red,zero)
                model,diagnostic=residual_probe(red,zero,np.eye(len(g))*.25,g,
                                max_directions=(cap-4)//2,holdouts=1)
                w,V=np.linalg.eigh(model.H)
                step=limit(spectral_step(w,V,g,.08)[0])
                en,gn=controlled(red,step)
                rec.append(dict(action='limited_probe',diagnostic=diagnostic,step=step,E=en,
                                old=norm(g),observed=norm(gn),predicted=norm(g+model.H@step)))
                report.update(status='insufficient_for_certificate',classification='BUDGET_EXHAUSTED')
                a.update(termination='limited_probe',calls=s.calls-start)
                return report
            try:
                epoch_start=len(rec)
                if variant=='refined':
                    from bridge import optimize
                    r,y=optimize(s,o,y,Q,v,rec)
                else:
                    r=local(red,np.zeros(Q.shape[1]),rec,prior=v,variant=variant,verify=verify,
                            limit=limit,retract=retract,gtol=pol.gtol,h=pol.h,ctol=pol.ctol,maxiter=min(28,pol.maxiter))
                    y=red.unpack(r['z'])
                # Post-hoc opt-in repair. A finite chart boundary is not SCF failure.
                # Only rebase at the accepted iterate, never at a rejected trial.
                events=rec[epoch_start:]
                boundary=sum(t.get('why')=='chart reach' for t in events)
                if (rechart and r['status'] in ('collapsed','domain_rejected','iteration_limit')
                        and boundary>=2 and norm(r['z'])>=1.0 and o.budget-o.calls>=6*Q.shape[1]+1):
                    new=chart(y,s.m)
                    if new.geometry_status==ch.geometry_status and new.Q.shape==Q.shape:
                        D=new.Q.T@((s.s**2)[:,None]*Q)
                        sv=np.linalg.svd(D,compute_uv=False)
                        rec.append(dict(action='rechart',cause='chart reach',status=r['status'],
                                        boundary=boundary,x=y,overlap=sv,carry=False,calls=s.calls))
                        Q=new.Q
                        red=ReducedOracle(o,y,Q)
                        r=local(red,np.zeros(Q.shape[1]),rec,variant='combined',verify=verify,
                                limit=limit,retract=retract,gtol=pol.gtol,h=pol.h,ctol=pol.ctol,
                                maxiter=min(28,pol.maxiter))
                        y=red.unpack(r['z'])
                a['termination']=r['status']
                if r['status']!='index1':
                    if variant!='refined' and i==0 and s.budget-s.calls>=6*Q.shape[1]+18:
                        rec.append(dict(action='fresh_chart_Q02',cause=r['status'],calls=s.calls))
                        fallback=workflow(s,y,'optts','Q02')
                        if fallback['local']:y=fallback['x']
                        else:
                            a['fallback']=fallback['status'];continue
                    else:continue
                z=center(s,y)
                if z['status']!='index1':
                    a['termination']=z['status'];continue
                s.verify(z['x'],z['certificate'])
                report.update(z,local=True,classification='LOCAL_INDEX1')
                save_json(folder/'ts.json',packet(s,z['x'],z['certificate']))
                if task=='full':
                    report['integrator']='bdf2'
                    b=workflow(s,z['x'],'connect',integrator='bdf2')
                    report.update({k:v for k,v in b.items() if k in ('irc','audit','connected','status')})
                    if b['connected']:
                        report['classification']='CONNECTED'
                        if m.get('goals') or 'product' in m:
                            from generation import target
                            t=target(m,x,b,s.m)
                            report.update(target=t,classification='TARGET_MATCH' if t['match'] else 'WRONG_TARGET')
                break
            except (GeometryDomainRejected,BudgetExhausted) as ex:
                a['termination']=type(ex).__name__
                if i+1>=min(3,len(queue)):raise
            finally:a['calls']=s.calls-start
        return report
    except (GeometryDomainRejected,BudgetExhausted) as ex:
        report.update(status=type(ex).__name__,reason=str(ex))
        if not report['local']:report['classification']='BUDGET_EXHAUSTED' if isinstance(ex,BudgetExhausted) else 'DOMAIN_REJECTED'
        return report
    finally:
        report['accounting']=s.accounting()
        save_json(folder/'advanced.json',report)
