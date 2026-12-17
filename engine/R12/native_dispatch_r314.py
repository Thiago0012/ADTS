"""Explicit R31.4 dispatch for the pinned SC01 native driver, not a new engine.
The ordinary run_sc01.py and all historical executors remain unchanged.
"""
import hashlib, csv
from pathlib import Path
import numpy as np
from integrated_r314 import Policy, Session, execute, save_json, VERSION, jsonable

TASKS=('opt','freq','optts','optts-connect','connect','adtssearch')
MODULES=('hess_r314.py','freq_r314.py','optts_r314.py','irc_r314.py','r22_local_reference.py','integrated_r314.py','native_dispatch_r314.py','run_r314_driver.py','run_r314.py')
def fingerprint():
    root=Path(__file__).parent;h=hashlib.sha256()
    for f in MODULES:
        h.update(f.encode()+b'\0'+hashlib.sha256((root/f).read_bytes()).digest())
    return h.hexdigest()

def policy_from_input(d):
    if d.get('surrogate'):raise ValueError('R31.4 Q02 does not support the optional R22 GP surrogate')
    # Branch controls have new meanings. Legacy branch_integrator is retained in
    # input provenance; Q02 explicitly uses trap_exp. No silent accuracy change.
    s=d.get('search',{});mesh=int(s.get('mesh',7));budget=int(d['budget'])
    return Policy(gtol=d['gtol'],ctol=d['ctol'],h=d['hess_step'],radius=d['trust_radius'],maxiter=d['geom_maxiter'],
                  max_steps=d['branch_maxiter'],irc_integrator='trap_exp',monitor_every=12,branch_step=d.get('branch_step',.12),max_modes=d.get('mode_directions',0) or 6,min_pair_bohr=.35,path_tol=min(.005,d['path_agreement_tol']),mesh=mesh,samples=max(mesh,2*mesh+1),
                  max_pairs=s.get('max_pairs',4),max_seeds=s.get('candidates',12),relax=s.get('relax',True),
                  min_budget=min(budget,600),refine_budget=min(budget,1400),irc_budget=min(budget,8000),sample_budget=min(budget,500))

def xyz(path,els,x,comment):
    z=np.asarray(x,float)*.529177210903
    path.write_text(str(len(els))+'\n'+str(comment)+'\n'+''.join(f'{e:2s} {a:.12f} {b:.12f} {c:.12f}\n' for e,(a,b,c) in zip(els,z)))

def export_cert(root,els,x,c):
    root.mkdir(parents=True,exist_ok=True);xyz(root/'geometry.xyz',els,x,c.get('kind','unconfirmed'));save_json(root/'classification.json',c)
    if 'frequencies_cm1' in c:np.savetxt(root/'frequencies.cm-1.txt',c['frequencies_cm1'],header='ADTS-FREQ signed cm^-1; negative represents imaginary')
    if 'projected_hessian' in c:np.savetxt(root/'projected_hessian.txt',c['projected_hessian'],header='Eh/(bohr^2 u); chart in classification.json')

def export_irc(root,els,r):
    root.mkdir(parents=True,exist_ok=True)
    rows=[]
    for i,b in enumerate(r.get('branches',[])):
        p=root/f'branch_{i+1:02d}';p.mkdir(exist_ok=True);save_json(p/'path.json',b)
        lines=[]
        for k,v in enumerate(b.get('path',[])):
            if 'cartesian_bohr' not in v:continue
            x=np.asarray(v['cartesian_bohr'])*.529177210903
            rows.append([i+1,b['sign'],b['level'],k,v['stage'],b['sign']*v['arc'],v['E'],
                         v['E']-b['path'][0]['E'],v['stationarity_norm'],v['step'],v.get('method'),
                         v.get('local_indicator'),v.get('tolerance'),v.get('evaluation_id'),
                         'SCF_checked' if v.get('evaluation_id') else 'analytic',
                         any(t.get('warning') and t['arc']==v['arc'] for t in b.get('warnings',[]))])
            lines.append(str(len(els))+f'\npoint={k} E_Eh={v["E"]:.16g}\n'+''.join(f'{e:2s} {a:.12f} {bb:.12f} {c:.12f}\n' for e,(a,bb,c) in zip(els,x)))
        (p/'trajectory.xyz').write_text(''.join(lines))
        if lines and b.get('endpoint'):export_cert(p/'endpoint',els,b['path'][-1]['cartesian_bohr'],b['endpoint'])

    with open(root/'path_profile.csv','w',newline='') as stream:
        w=csv.writer(stream,lineterminator='\n')
        w.writerow('branch sign level point stage arc_signed E_Eh delta_vs_TS_Eh g_cart step method indicator tolerance id electronic transverse_alert'.split())
        w.writerows(rows)


def dispatch(native,d,x,m,els,structures,memory,rep):
    """Call inside the original resource/thread/lock/checkpoint lifecycle."""
    from dataclasses import asdict
    p=policy_from_input(d);task=d['task'];session=Session(native,m,p,budget=d['budget'])
    root=rep.results/'r314';root.mkdir(parents=True,exist_ok=True)
    save_json(root/'policy.json',dict(policy=asdict(p),protocol=native.pid,version=VERSION,legacy_branch_integrator=d.get('branch_integrator'),legacy_branch_displacement=d.get('branch_displacement'),effective_kick=p.irc().kick,note='Standard parser rejects explicit branch_integrator, branch_step, branch_displacement and path_agreement_tol. Implicit historical defaults overridden by Q02 as recorded in policy.'))
    rep.event('R314_POLICY',**asdict(p))
    def checkpoint(r):
        save_json(root/'progress.json',r)
        rep.event('R314_PROGRESS',status=r['status'],attempted_Eg=session.calls,requests=session.requests)
    try:
        r=execute(session,task,x,structures=structures,seeds=memory,progress=checkpoint)
        if task=='freq' and r['status'] in ('minimum','index1','higher_index'):
            from freq_r314 import spectrum_ok
            if not spectrum_ok(r['certificate']):
                raise ValueError('invalid Q01 spectral contract')
    except (Exception, KeyboardInterrupt) as exc:
        if task in TASKS:
            err=dict(status='interrupted' if isinstance(exc,KeyboardInterrupt) else 'incomplete',
                     reason=repr(exc),x=x,protocol=session.pid,version=VERSION,
                     accounting=session.accounting(),certificate=None)
            checkpoint(err)
            save_json(root/'result.json',err)
        raise
    save_json(root/'result.json',r)
    status='inconclusive';summary=dict(r314_status=r['status'],r314_result='r314/result.json',r314_accounting=r['accounting'],r314_policy=asdict(p))
    if task=='adtssearch':
        for i,e in enumerate(r['endpoints']):
            if e['certificate'] is not None:export_cert(root/'endpoints'/f'{i:03d}',els,e['x'],e['certificate'])
        for i,a in enumerate(r['attempts']):
            rr=a['refinement'];q=root/'candidates'/f'{i:03d}';q.mkdir(parents=True,exist_ok=True);save_json(q/'attempt.json',a)
            if rr.get('certificate') is not None:export_cert(q,els,rr['x'],rr['certificate'])
            if 'irc' in a:export_irc(q/'irc',els,a['irc'])
        save_json(root/'network.json',{k:r[k] for k in ('nodes','saddles','edges','requested_routes','identity_ambiguities','status','coverage_limited')})
        summary.update(n_nodes=len(r['nodes']),n_edges=len(r['edges']),n_saddles=len(r['saddles']),coverage_limited=r['coverage_limited'])
        status='nuclear_network' if r['edges'] else 'connectivity_inconclusive'
        # Do not count an unrelated edge as a requested connection. Summary and
        # exit code distinguish a network with edges but missing requested routes.
        if r['requested_routes'] and any(v['route'] is None for v in r['requested_routes']):status='connectivity_inconclusive'
    else:
        c=r.get('certificate');y=r['x'];xyz(root/'final.xyz',els,y,r['status']);summary['geometry_bohr']=jsonable(y)
        if c is not None:export_cert(root/'final',els,y,c);summary['E']=float(c['E'])
        if 'irc' in r:export_irc(root/'irc',els,r['irc'])
        if task=='opt' and r['status']=='minimum':status='minimum_nuclear'
        elif task=='freq' and r['status'] in ('minimum','index1','higher_index'):status={'minimum':'minimum_nuclear','index1':'index1_nuclear','higher_index':'higher_index_nuclear'}[r['status']]
        elif task=='optts' and r['status']=='index1':status='index1_nuclear'
        elif task in ('connect','optts-connect'):status='nuclear_connectivity' if r['status']=='empirical_irc_agreement' else 'connectivity_inconclusive'
    summary['status']=status;rep.line('R31.4 Q02 integrated nuclear workflow | '+r['status']);rep.event('R314_RESULT',status=status,r314_status=r['status'],accounting=r['accounting'])
    return summary
