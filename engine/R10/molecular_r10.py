"""Bridge adaptive traces to a declared molecular E/g oracle (atomic units).
Nuclear certification only; electronic stability and physical-model convergence separate.
"""
import numpy as np,itertools
from pathlib import Path
from search_r9 import chart, optimize, same, rank_graph, dump, K
from vibrations_r10 import classify
from scipy.linalg import null_space
from paths_r7 import distance
from idpp_r9 import gen
from input_r7 import write_xyz
from pes_r10 import trace,refine
from branch_r10 import descend

def mass_align(a,b,m):
    c=np.average(a,axis=0,weights=m);d=np.average(b,axis=0,weights=m);u,_,v=np.linalg.svd(((b-d)*m[:,None]).T@(a-c));return (b-d)@u@np.diag([1,1,np.linalg.det(u@v)])@v+c

def frame(a,b,m):
    a=np.asarray(a,float);b=mass_align(a,np.asarray(b,float),m);mid=(a+b)/2;Q,V,s=chart(mid,m);pack=lambda x:V.T@(s*(x-mid).ravel());unpack=lambda q:mid+(Q@q).reshape(a.shape);u,v=pack(a),pack(b);err=max(np.max(abs(unpack(u)-a)),np.max(abs(unpack(v)-b)))
    if err>1e-6 or Q.shape[1]!=chart(a,m)[0].shape[1] or Q.shape[1]!=chart(b,m)[0].shape[1]:
        # Fallback retains rotation coordinates, instead of excluding valid bent/linear paths.
        # Final geometry is reclassified in its own physical vibrational space.
        T=s[:,None]*np.tile(np.eye(3),(len(a),1));V=null_space(T.T);Q=V/s[:,None];u,v=pack(a),pack(b);err=max(np.max(abs(unpack(u)-a)),np.max(abs(unpack(v)-b)))
    if err>1e-6:raise ValueError(f'Endpoint chart projection failed ({err:.3g} bohr)')
    return a,b,mid,Q,pack,unpack,u,v,float(err)

def pair(o,a,b,m,gtol=1e-5,mesh=13,candidates=3,relax=True,memory=(),maxiter=40,connect=True):
    a,b,mid,Q,pack,unpack,u,v,err=frame(a,b,m);direction=v-u
    def eg(q):
        E,g=o.eg(unpack(q));return E,Q.T@g.ravel()
    offsets=[('linear',np.zeros_like(u))];geom,_=gen(a,b,3)
    for i,path in enumerate(geom):
        z=mass_align(mid,np.array(path[1]['x']),m);offset=pack(z)-(u+v)/2;offset-=direction*(offset@direction)/(direction@direction)
        if all(np.linalg.norm(offset-p)>1e-4 for _,p in offsets):offsets.append((f'idpp_{i}',offset))
    paths=[];pool=[]
    for label,off in offsets:
        t=trace(eg,u,v,off,initial=3,max_samples=mesh,etol=2e-4,dtol=.125,relax=relax,gtol=gtol*2);paths.append(dict(label=label,**t))
        pool.extend(dict(p,path=label) for p in t['peaks'])
    for label,x in memory:
        # Memory is a geometry seed, never imported energy. Project only if representable.
        z=mass_align(mid,np.asarray(x,float),m);q=pack(z)
        if np.max(abs(unpack(q)-z))>.05:continue
        e,g=eg(q);pool.append(dict(source='memory',path=label,x=q.tolist(),E=e,gradient=float(np.linalg.norm(g))))
    # One seed per distinct basin trace first; then low residual and high energy portfolios.
    order=[]
    for label,_ in offsets:
        p=[p for p in pool if p['path']==label]
        if p:order.append(min(p,key=lambda z:z['gradient']))
    order.extend(sorted(pool,key=lambda z:-z['E']));order.extend(sorted(pool,key=lambda z:z['gradient']));selected=[]
    for p in order:
        if all(np.linalg.norm(np.array(p['x'])-np.array(s['x']))>.04 for s in selected):selected.append(p)
        if len(selected)>=candidates:break
    runs=[]
    for p in selected:
        r=refine(eg,p['x'],direction,gtol=gtol*.1,maxiter=maxiter);z=unpack(np.array(r['x']));c,mode=classify(o,z,m,gtol);entry=dict(seed=p,refiner=r,x=z.tolist(),classification=c,branches=[],verified=False,requested=False);runs.append(entry)
        if c['kind']!='index1' or not connect:continue
        for st,tol in ((.18,.12),(.04,.06)):
            for sign in (-1,1):entry['branches'].append(descend(o,z,c,mode,m,sign,st,gtol,maxiter=max(200,5*maxiter),local_tol=tol))
        br=entry['branches'];entry['verified']=bool(all(t['status']=='minimum_recovered' for t in br) and all(len(br[i]['path'])!=len(br[i+2]['path']) or any(not np.array_equal(a['x'],b['x']) for a,b in zip(br[i]['path'],br[i+2]['path'])) for i in range(2)) and all(same(np.array(br[i]['x']),br[i]['classification'],np.array(br[i+2]['x']),br[i+2]['classification']) for i in range(2)))
    return dict(frame_error=err,frame_dimension=Q.shape[1],paths=paths,candidates=runs,mode='relaxed' if relax else 'unrelaxed',warning='Finite search; no proof of global PES completeness or electronic stability')

def network(o,structures,m,root,gtol=1e-5,mesh=13,candidates=3,relax=True,memory=(),maxiter=40,connect=True,max_pairs=None):
    root=Path(root);root.mkdir(parents=True,exist_ok=True);r=dict(protocol_id=o.pid,endpoints=[],pairs=[],nodes=[],edges=[],status='incomplete',warning='Nuclear-only connections; rankings are electronic bottlenecks of verified sampled paths')
    def save():r.update(evaluations=o.calls);dump(root/'search.json',r)
    def add_node(x,c):
        matches=[i for i,n in enumerate(r['nodes']) if all(same(np.array(x),c,np.array(p['x']),p) for p in n['members'])]
        if len(matches)>1:return None
        if matches:i=matches[0]
        else:i=len(r['nodes']);r['nodes'].append(dict(x=np.asarray(x).tolist(),E=c['E'],members=[]))
        r['nodes'][i]['members'].append(dict(x=np.asarray(x).tolist(),E=c['E']));return i
    for k,(label,x) in enumerate(structures):
        y,info=optimize(o,x,m,gtol,maxiter*3);c,_=classify(o,y,m,gtol);drift=distance(x,y);valid=c['kind']=='minimum' and drift[1]<=.5;i=add_node(y,c) if valid else None;r['endpoints'].append(dict(label=label,x=y.tolist(),classification=c,optimizer=info,drift_A=drift,node=i));save()
    pairs=list(itertools.combinations(range(len(structures)),2));r['pair_coverage']=dict(requested=len(pairs),planned=len(pairs) if max_pairs is None else min(max_pairs,len(pairs)))
    for a,b in pairs[:max_pairs]:
        A,B=r['endpoints'][a],r['endpoints'][b];p=dict(endpoints=[a,b],status='incomplete');r['pairs'].append(p);save()
        if A['node'] is None or B['node'] is None:p['status']='endpoint_not_certified_or_identity_uncertain';save();continue
        if A['node']==B['node']:p['status']='collapsed_to_same_minimum';save();continue
        p.update(pair(o,np.array(A['x']),np.array(B['x']),m,gtol,mesh,candidates,relax,memory,maxiter,connect));p['status']='no_verified_direct_edge';save()
        for j,t in enumerate(p['candidates']):
            if hasattr(o,'els'):write_xyz(root/f'pair{a}_{b}_candidate{j}.xyz',o.els,np.array(t['x']),t['classification']['kind'])
            if not t['verified']:continue
            ends=[add_node(np.array(s['x']),s['classification']) for s in t['branches'][:2]]
            if None in ends or ends[0]==ends[1]:t['verified']=False;t['reason']='ambiguous_or_same_minimum';continue
            c=t['classification'];t['requested']=sorted(ends)==sorted([A['node'],B['node']]);
            if not any(sorted(ed['ends'])==sorted(ends) and distance(np.array(ed['x']),np.array(t['x']))[0]<.015 and abs(ed['E']-c['E'])*K<.05 for ed in r['edges']):r['edges'].append(dict(ends=ends,E=c['E'],x=t['x'],source=[a,b,j],status='nuclear_path_step_agreement'))
            if t['requested']:p['status']='requested_nuclear_connection'
        p['direct_rank']=sorted([dict(candidate=i,barrier_kcal=(t['classification']['E']-A['classification']['E'])*K) for i,t in enumerate(p['candidates']) if t['requested']],key=lambda t:t['barrier_kcal']);save()
    r['rankings']=[dict(start=a,end=b,**rank_graph(r['nodes'],r['edges'],a,b)) for a,b in itertools.combinations(range(len(r['nodes'])),2)];r['status']='nuclear_network' if r['edges'] else 'no_confirmed_connection';save();return r
