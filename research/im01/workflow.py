"""IM01 shared workflow. The standalone interface always recertifies imported coordinates."""
import hashlib,json
import numpy as np
from integrated_r314 import execute,Session,connection,save_json,jsonable
from optts_r314 import full_hessian,ReducedOracle,BudgetExhausted,GeometryDomainRejected
from freq_r314 import chart
from molecular import recover
from implicit import center,connect
from qualification import audit

def digest(x):
    return hashlib.sha256(json.dumps(jsonable(x),allow_nan=False,sort_keys=True,separators=(',',':')).encode()).hexdigest()

def packet(s,x,c):
    s.verify(x,c)
    if c['kind']!='index1':raise ValueError('not a saddle')
    payload=dict(schema='ADTS-IM01/1',protocol=s.pid,elements=list(s.native.els),
                 units='bohr',x=x,masses=s.m,key=s.native.key(x))
    return dict(data=payload,sha256=digest(payload))

def restore(s,b):
    a=b['data']
    if b['sha256']!=digest(a):raise ValueError('bad geometry checksum')
    x=np.array(a['x'],float)
    if (a['schema']!='ADTS-IM01/1' or a['units']!='bohr' or a['protocol']!=s.pid or
        a['elements']!=list(s.native.els) or not np.array_equal(a['masses'],s.m) or
        x.shape!=(len(s.m),3) or not np.isfinite(x).all() or s.native.key(x)!=a['key']):
        raise ValueError('incompatible restart')
    return x

def optimize(s,x,optimizer,interval=None):
    if interval and optimizer!="AB":raise ValueError("refresh requires AB")
    if optimizer=='Q02':
        r=execute(s,'optts',x)
        if r['status']!='iteration_limit':return r
        # A distinct, bounded recovery stage. Use the last accepted geometry
        # only, never select an arbitrary point from an FD stencil.
        y=np.asarray(r['x']);p=s.policy;Q=chart(y,s.m).Q;n=Q.shape[1]
        if s.budget-s.calls<6*n+24 or np.linalg.norm(s.eg(y)[1])>10*p.gtol:return r
        H,asym=full_hessian(ReducedOracle(s.view(2*n),y,Q),np.zeros(n),p.h)
        w=np.linalg.eigvalsh(H)
        if (asym>1.e-5 or n<2 or w[0]>=-p.ctol or w[1]<=p.ctol or
                w[-1]<1000*abs(w[0])):return r
        from curved import curved
        from internal_chart import Internal
        try:Internal(y,Q,s.native.els)
        except ValueError:return r
        rec=dict(initial=r,stage='soft_mode_recovery',initial_asymmetry=asym)
        return curved(s,y,H,s.native.els,rec,reserve=4*n+12)
    if optimizer!='AB':raise ValueError('unknown optimizer')
    p=s.policy;Q=chart(x,s.m).Q;n=Q.shape[1]
    if s.budget-s.calls<=6*n+14:raise BudgetExhausted('no room for curvature probes and Q01')
    H,asym=full_hessian(ReducedOracle(s.view(2*n),x,Q),np.zeros(n),p.h)
    if asym>1e-5:return dict(status='unresolved_prior',asymmetry=asym)
    if interval:
        from periodic import periodic
        return periodic(s,x,Q,H,interval)
    return recover(s,x,s.native.els,H,'AB',reserve=4*n+12)

def workflow(s,x,task='full',optimizer='Q02',integrator='bdf2',checkpoint=None,interval=None):
    if type(s) is not Session or task not in ('full','optts','freq','connect'):
        raise ValueError('invalid session or task')
    if integrator not in ('bdf2','trap_exp'):raise ValueError('invalid integrator')
    p=s.policy
    if (p.gtol>1e-5 or p.h!=.003 or p.ctol!=1e-6 or p.rigid_tol>1e-7 or
        p.min_pair_bohr<.35 or p.path_tol>.005 or p.energy_tol>1e-6 or p.identity_tol>.002
        or p.irc_integrator!='trap_exp'):raise ValueError('invalid policy')
    report=dict(task=task,optimizer=optimizer,integrator=integrator,status='incomplete',
                protocol=s.pid,local=False,connected=False)
    try:
        if task=='freq':
            c=s.certify(x)
            if c['kind'] in ('minimum','index1','higher_index'):s.verify(x,c)
            report.update(status=c['kind'],certificate=c,x=x,local=c['kind']=='index1')
            return report
        if task!='connect':
            r=optimize(s,x,optimizer,interval);report['optimization']=r
            if r['status']!='index1':
                report['status']=r['status'];return report
            x=r['x']
        z=center(s,x)
        report.update(z)
        if z['status']!='index1':return report
        report['local']=True
        if checkpoint is not None:save_json(checkpoint,packet(s,z['x'],z['certificate']))
        if task=='optts':return report
        b=(connect if integrator=='bdf2' else connection)(s,z['x'])
        report['irc']=b
        q=audit(s,b);report['audit']=q
        if not q['supported']:b['edges']=[]
        report.update(status='connected' if q['supported'] else
                       b['status'] if b['status']!='empirical_irc_agreement' else q['status'],
                       connected=q['supported'])
    except (BudgetExhausted,GeometryDomainRejected) as e:
        report.update(status=type(e).__name__,reason=str(e))
    finally:report['accounting']=s.accounting()
    return report

def multi(s,seeds,task,optimizer,integrator,folder,interval=None):
    from integrated_r314 import Network
    if task not in ('optts','full') or len(seeds)>s.policy.max_seeds:raise ValueError('invalid seed list')
    net=Network(s);jobs=[];edges={};bad=set()
    for i,x in enumerate(seeds):
        part=folder/f'seed_{i:02d}'
        mark=s.calls
        r=workflow(s,x,task,optimizer,integrator,part/'ts.json',interval)
        r['stage_Eg']=s.calls-mark
        save_json(part/'result.json',r)
        row=dict(seed=i,Eg=r['stage_Eg'],status=r['status'],local=r['local'],connected=r['connected'])
        jobs.append(row)
        if not r['local']:continue
        sid,_=net.register(net.saddles,r['x'],r['certificate'])
        row['saddle']=sid
        if sid is None or not r['connected']:continue
        pair=[]
        for j in (1,3):
            c=r['audit']['endpoints'][j].get('linear',r['irc']['branches'][j]['endpoint'])
            pair.append(net.register(net.nodes,c['geometry_bohr'],c)[0])
        if None in pair or pair[0]==pair[1] or (sid in edges and sorted(pair)!=sorted(edges[sid]['ends'])):
            bad.add(sid);edges.pop(sid,None)
        elif sid not in bad:edges[sid]=dict(saddle_id=sid,ends=pair,seed=i)
    net.edges=list(edges.values())
    good=all(j['connected' if task=='full' else 'local'] for j in jobs) and not bad and not net.ambiguities
    return dict(task=task,protocol=s.pid,status="complete_seeds" if good else 'partial_seeds',jobs=jobs,
        conflicts=sorted(bad),network=net.result(),local=good,connected=task=='full' and good,accounting=s.accounting())
