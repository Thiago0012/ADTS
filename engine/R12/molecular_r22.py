"""Bridge adaptive traces to a declared molecular E/g oracle (atomic units).
Nuclear certification only; electronic stability and physical-model convergence separate.
"""
import numpy as np,itertools
from pathlib import Path
from search_r9 import chart, optimize, same, rank_graph, dump, K
from vibrations_r22 import classify
from scipy.linalg import null_space
from paths_r7 import distance
from idpp_r9 import gen
from input_r7 import write_xyz
from exploration_r22 import discover
from molecular_math_r22 import molecular
from internals_r22 import metric,PairDescriptor
from graph_r22 import rank_graph
from identity_r22 import same,identity
from branch_r22 import trace as descend,connectivity_audit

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

def pair(o,a,b,m,gtol=1e-5,mesh=13,candidates=3,relax=True,memory=(),maxiter=40,connect=True,progress=None,math_options=None):
    a,b,mid,Q,pack,unpack,u,v,err=frame(a,b,m);direction=v-u
    def eg(q):
        E,g=o.eg(unpack(q));return E,Q.T@g.ravel()
    offsets=[('linear',np.zeros_like(u))];geom,_=gen(a,b,3)
    for i,path in enumerate(geom):
        z=mass_align(mid,np.array(path[1]['x']),m);offset=pack(z)-(u+v)/2;offset-=direction*(offset@direction)/(direction@direction)
        if all(np.linalg.norm(offset-p)>1e-4 for _,p in offsets):offsets.append((f'idpp_{i}',offset))
    mem=[];unrepresented=[]
    for label,x in memory:
        z=mass_align(mid,np.asarray(x,float),m);q=pack(z)
        if np.max(abs(unpack(q)-z))>.05:unrepresented.append(label);continue
        mem.append((label,q))
    def on_progress(stage,label,data):
        if not progress:return
        if stage=='sample':data=dict(data,cartesian_bohr=unpack(np.asarray(data['x'])).tolist())
        elif stage=='trace':
            for sample in data['samples']:sample['cartesian_bohr']=unpack(np.asarray(sample['x'])).tolist()
        progress(stage,label,data)
    mo=math_options or {};local_options=dict(radius=mo.get("radius",.3),h=mo.get("h",.003),max_modes=mo.get("max_modes",0),surrogate=mo.get("surrogate",False) and Q.shape[1]<160,H0=metric(mid,Q,getattr(o,"els",None))[0],descriptor=PairDescriptor(mid,Q) if mo.get("surrogate",False) and Q.shape[1]<160 else None)
    search=discover(eg,u,v,offsets[1:],mem,mesh,max(1,candidates),gtol*.1,maxiter,relax,on_progress,local_options);runs=[]
    for rr in search['runs']:
        p,r=rr['seed'],rr['refiner'];z=unpack(np.array(r['x']));c,mode=classify(o,z,m,gtol,mo.get("h",.003),mo.get("ctol",1e-6),expected="index1");entry=dict(seed=p,refiner=r,x=z.tolist(),classification=c,branches=[],verified=False,requested=False);runs.append(entry)
        if progress:progress('candidate',str(len(runs)-1),entry)
        if c['kind']!='index1' or not connect:continue
        if any(t['verified'] and same(z,c,np.array(t['x']),t['classification']) for t in runs[:-1]):entry['reason']='duplicate_candidate_within_strict_identity';continue
        for st,tol in ((.18,.12),(.04,.06)):
            for sign in (-1,1):
                if hasattr(o,'event'):o.event('BRANCH_BEGIN',sign=sign,max_step=st)
                entry['branches'].append(descend(o,z,c,mode,m,sign,st,gtol,maxiter=mo.get('branch_maxiter',max(200,5*maxiter)),local_tol=tol,integrator=mo.get('branch_integrator','ab2')))
                if progress:progress('candidate',str(len(runs)-1),entry)
        br=entry['branches'];entry['connectivity_audit']=connectivity_audit(br,z,m,mo.get('path_agreement_tol',.02));entry['verified']=entry['connectivity_audit']['accepted']
    paths=search['paths']
    for tr in paths:
        for sample in tr['samples']:sample['cartesian_bohr']=unpack(np.asarray(sample['x'])).tolist()
    return dict(frame_error=err,frame_dimension=Q.shape[1],paths=paths,candidates=runs,transverse_splits=search['splits'],pending_seeds=search['pending'],unrepresented_memory=unrepresented,mode='relaxed' if relax else 'unrelaxed',warning='Finite search; no proof of global PES completeness or electronic stability')

def network(o,structures,m,root,gtol=1e-5,mesh=13,candidates=3,relax=True,memory=(),maxiter=40,connect=True,max_pairs=None,math_options=None):
    root=Path(root);root.mkdir(parents=True,exist_ok=True);r=dict(protocol_id=o.pid,endpoints=[],pairs=[],nodes=[],edges=[],identity_ambiguities=[],status='incomplete',warning='Nuclear-only connections; rankings are electronic bottlenecks of verified sampled paths')
    def save():
        r.update(evaluations=o.calls);dump(root/'search.json',r)
        if hasattr(o,'network_update'):o.network_update(r)
    def add_node(x,c):
        comparisons=[(i,[identity(x,c,np.array(p['x']),p) for p in n['members']]) for i,n in enumerate(r['nodes'])]
        matches=[i for i,cs in comparisons if all(v['state']=='same' for v in cs)]
        ambiguous=[i for i,cs in comparisons if not all(v['state']=='distinct' for v in cs) and i not in matches]
        if len(matches)>1 or ambiguous:
            r['identity_ambiguities'].append(dict(kind='minimum',x=np.asarray(x).tolist(),E=c['E'],matches=matches,ambiguous=ambiguous));return None
        if matches:i=matches[0]
        else:i=len(r['nodes']);r['nodes'].append(dict(x=np.asarray(x).tolist(),E=c['E'],members=[]))
        r['nodes'][i]['members'].append(dict(x=np.asarray(x).tolist(),E=c['E']));return i
    save()
    for k,(label,x) in enumerate(structures):
        if hasattr(o,"event"):o.event("ENDPOINT_OPTIMIZATION",label=label,index=k)
        mo=math_options or {};y,info,_=molecular(o,x,m,"minimum",gtol,maxiter=maxiter,radius=mo.get("radius",.3),h=mo.get("h",.003),ctol=mo.get("ctol",1e-6));c=info['classification'];drift=distance(x,y);valid=c['kind']=='minimum' and drift[1]<=.5;i=add_node(y,c) if valid else None;r['endpoints'].append(dict(label=label,x=y.tolist(),classification=c,optimizer=info,drift_A=drift,node=i));save()
    pairs=list(itertools.combinations(range(len(structures)),2));r['pair_coverage']=dict(requested=len(pairs),planned=len(pairs) if max_pairs is None else min(max_pairs,len(pairs)))
    for a,b in pairs[:max_pairs]:
        if hasattr(o,"event"):o.event("PAIR_SEARCH",start=a,end=b)
        A,B=r['endpoints'][a],r['endpoints'][b];p=dict(endpoints=[a,b],status='incomplete');r['pairs'].append(p);save()
        p['provisional_endpoints']=A['node'] is None or B['node'] is None
        if not p['provisional_endpoints'] and A['node']==B['node']:p['status']='collapsed_to_same_minimum';save();continue
        if distance(np.array(A['x']),np.array(B['x']))[0]<1e-6:p['status']='coincident_optimized_geometries';save();continue
        def progress(stage,label,data):
            if stage=='sample':
                if hasattr(o,'sample'):o.sample([a,b],label,data)
                return
            if stage=='trace':p.setdefault('paths',[]).append(data)
            elif stage=='refine_done':p.setdefault('chart_refinements',[]).append(data)
            elif stage=='candidate':
                cands=p.setdefault('candidates',[]);j=int(label)
                if j==len(cands):cands.append(data)
                else:cands[j]=data
            if hasattr(o,'event'):o.event('SEARCH_PROGRESS',stage_name=stage,label=label)
            save()
        p.update(pair(o,np.array(A['x']),np.array(B['x']),m,gtol,mesh,candidates,relax,memory,maxiter,connect,progress,math_options));p['status']='no_verified_direct_edge';save()
        for j,t in enumerate(p['candidates']):
            if hasattr(o,'els'):write_xyz(root/f'pair{a}_{b}_candidate{j}.xyz',o.els,np.array(t['x']),t['classification']['kind'])
            if not t['verified']:continue
            ends=[add_node(np.array(s['x']),s['classification']) for s in t['branches'][:2]]
            if None in ends or ends[0]==ends[1]:t['verified']=False;t['reason']='ambiguous_or_same_minimum';continue
            c=t['classification'];t['requested']=not p['provisional_endpoints'] and sorted(ends)==sorted([A['node'],B['node']]);
            edge_matches=[identity(t['x'],c,ed['x'],ed) for ed in r['edges'] if sorted(ed['ends'])==sorted(ends)]
            if any(v['state']=='ambiguous' for v in edge_matches):
                t['verified']=False;t['requested']=False;t['reason']='saddle_identity_requires_review';r['identity_ambiguities'].append(dict(kind='saddle',source=[a,b,j],comparisons=edge_matches));continue
            if not any(v['state']=='same' for v in edge_matches):r['edges'].append(dict(ends=ends,E=c['E'],x=t['x'],source=[a,b,j],status='nuclear_path_step_agreement'))
            if t['requested']:p['status']='requested_nuclear_connection'
        p['direct_rank']=sorted([dict(candidate=i,barrier_kcal=(t['classification']['E']-A['classification']['E'])*K) for i,t in enumerate(p['candidates']) if t['requested']],key=lambda t:t['barrier_kcal']);save()
    r['rankings']=[dict(start=a,end=b,**rank_graph(r['nodes'],r['edges'],a,b)) for a,b in itertools.combinations(range(len(r['nodes'])),2)];r['status']='nuclear_network' if r['edges'] else 'no_confirmed_connection';save();return r
