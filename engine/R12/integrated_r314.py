"""R31.4 integrated experimental molecular workflow, immutable E/g protocol.
Coordinates bohr, masses u, energies Eh. No external electronic backend.
All positive classifications are empirical nuclear evidence, not proof of PES
coverage, electronic stability, chemical accuracy or kinetics.
"""
from dataclasses import dataclass, replace
from pathlib import Path
import json, os, heapq, hashlib
import numpy as np
from scipy.optimize import minimize
from optts_r314 import (Oracle, BudgetExhausted, GeometryDomainRejected, Settings as OptSettings,
    molecular_refine, ReducedOracle, path_seeds, norm)
from freq_r314 import chart, empirical_from_oracle
from irc_r314 import Settings as IRCSettings, connect_molecular
from r22_local_reference import local as legacy_local

BASE='53fc3bb84385f4246747a324dc0a28c744c149ff'
VERSION='R31.4-INTEGRATED-Q02'
EH_TO_KCAL=627.509474

def jsonable(a):
    if isinstance(a,np.ndarray):return a.tolist()
    if isinstance(a,np.generic):return a.item()
    if isinstance(a,dict):return {k:jsonable(v) for k,v in a.items()}
    if isinstance(a,(tuple,list)):return [jsonable(v) for v in a]
    return a

def save_json(path,data):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    tmp=path.with_suffix(path.suffix+'.tmp')
    tmp.write_text(json.dumps(jsonable(data),indent=2,allow_nan=False)+'\n');os.replace(tmp,path)

@dataclass(frozen=True)
class Policy:
    gtol:float=1e-5
    ctol:float=1e-6
    h:float=.003
    maxiter:int=100
    radius:float=.25
    maxdist:float=4.
    max_steps:int=4000
    max_modes:int=6
    branch_step:float=.12
    max_pairs:int=4
    max_seeds:int=12
    mesh:int=7
    samples:int=21
    offset:float=.6
    offset_modes:int=2
    neighbor_step:float=.2
    neighbor_modes:int=1
    min_budget:int=600
    refine_budget:int=1400
    irc_budget:int=8000
    sample_budget:int=500
    min_pair_bohr:float=.15
    rigid_tol:float=1e-7
    identity_tol:float=.002
    energy_tol:float=1e-6
    path_tol:float=.005
    irc_integrator:str='hybrid'
    monitor_every:int=0
    warning_seed_step:float=.05
    max_warning_sites:int=1
    fallback:bool=True
    relax:bool=True
    def __post_init__(self):
        for k in ('gtol','ctol','h','radius','maxdist','min_pair_bohr','branch_step','rigid_tol','identity_tol','energy_tol','path_tol','warning_seed_step'):
            v=getattr(self,k)
            if not np.isfinite(v) or v<=0:raise ValueError('invalid '+k)
        for k in ('maxiter','max_steps','max_modes','max_pairs','max_seeds','mesh','samples','min_budget','refine_budget','irc_budget','sample_budget'):
            v=getattr(self,k)
            if int(v)!=v or v<1:raise ValueError('invalid '+k)
        for k in ('offset_modes','neighbor_modes','monitor_every','max_warning_sites'):
            v=getattr(self,k)
            if int(v)!=v or v<0:raise ValueError('invalid '+k)
        if not 3<=self.mesh<=self.samples or not 0<self.radius<=.8 or not np.isfinite([self.offset,self.neighbor_step]).all() or min(self.offset,self.neighbor_step)<0:raise ValueError('invalid exploration policy')
        self.irc()
    def opt(self):return OptSettings(gtol=self.gtol,ctol=self.ctol,h=self.h,radius=self.radius,maxdist=self.maxdist,maxiter=self.maxiter,max_modes=self.max_modes)
    def irc(self):return IRCSettings(gtol=self.gtol,ctol=self.ctol,cert_h=self.h,max_steps=self.max_steps,max_step=self.branch_step,integrator=self.irc_integrator,monitor_every=self.monitor_every)

def evidence_digest(c):
    # Only accounting can differ across cache hits.
    payload={k:v for k,v in c.items() if k not in ('oracle_requests','exact_certificate_reuse','new_Eg')}
    return hashlib.sha256(json.dumps(jsonable(payload),allow_nan=False,sort_keys=True).encode()).digest()


class Session(Oracle):
    """One immutable native oracle, exact cache and one attempted-call budget.
    Protocol checked even on a cache hit. Guard applied to EVERY E/g, including
    finite differences, rejected trials and endpoint stencils. No projection of
    inconsistent rigid forces. Electronic root continuity is a separate gate.
    """
    def __init__(self,native,masses,policy=Policy(),budget=20000):
        self.native=native;self.pid=getattr(native,'pid',None)
        if not isinstance(self.pid,str) or not self.pid:raise ValueError('nonempty immutable protocol id required')
        self.m=np.asarray(masses,float).copy();self.policy=policy
        if self.m.ndim!=1 or len(self.m)<2 or not np.isfinite(self.m).all() or np.any(self.m<=0):raise ValueError('invalid masses')
        self.m.setflags(write=False);self.s=np.repeat(np.sqrt(self.m),3);self.s.setflags(write=False)
        self._identity=(self.m.tobytes(), self.policy, self.units)
        self._seals={}
        self._connections=set()
        self._root=getattr(native,'root_id',None)
        self._ranks=set()
        self._occ=None
        self.native_before=getattr(native,'calls',None);self.refusals=0;self.certificates={};self.audit=[]
        super().__init__(native.eg,budget)
    units=('Eh','bohr','u')
    def verify(self,x,c):
        """Local provenance check, not a trust mechanism for imported records."""
        from freq_r314 import spectrum_ok
        self.check()
        key=np.ascontiguousarray(x,float).tobytes()
        if (not spectrum_ok(c) or not np.array_equal(x,c.get('geometry_bohr'))
                or self._seals.get(key)!=evidence_digest(c)):
            raise ValueError('untrusted, stale or altered Q01 evidence')

    def check(self):
        if getattr(self.native,'root_id',None)!=self._root:raise RuntimeError('electronic root changed')
        if (self.m.tobytes(), self.policy, self.units)!=self._identity or not np.array_equal(self.s,np.repeat(np.sqrt(self.m),3)):
            raise RuntimeError('mass, policy or units changed: new session required')
        if getattr(self.native,'pid',None)!=self.pid:raise RuntimeError('native protocol changed: stop, do not reuse cache')
    def eg(self,x):
        self.check();x=np.asarray(x,float)
        if x.shape!=(len(self.m),3) or not np.isfinite(x).all():raise GeometryDomainRejected('invalid molecular geometry')
        if min(norm(x[i]-x[j]) for i in range(len(x)) for j in range(i))<=self.policy.min_pair_bohr:
            self.refusals+=1;raise GeometryDomainRejected('nuclei too close')
        ch=chart(x,self.m)
        if ch.geometry_status=='near_linear_ambiguous':self.refusals+=1;raise GeometryDomainRejected('near-linear rank ambiguous')
        before=self.calls
        e,g=super().eg(x);self.check()
        if self.calls>before and hasattr(self.native,'cache'):
            key=self.native.key(x)
            record=json.loads((self.native.cache/(key+'.json')).read_text())
            a=record['electronic']
            sc=a['scf_control']
            occ=(a['na'],a['nb'])
            gap=min(sc['orbital_gaps_Eh'])
            if self._occ is None:self._occ=occ
            self._ranks.add(a['eri_meta']['rank'])
            if (occ!=self._occ or not 0<=a['residual']<1.e-8 or not np.isfinite(gap)
                    or gap<=0 or record['protocol']!=self.pid or record['E']!=e
                    or not np.array_equal(record['g'],g) or not np.array_equal(record['x'],x)):
                self.memo.pop((x.shape,x.tobytes()),None)
                raise RuntimeError('electronic record or root control failed')
        if norm(ch.rigid.T@(g.ravel()/self.s))>self.policy.rigid_tol:
            self.refusals+=1;raise GeometryDomainRejected('rigid force inconsistency')
        return e,g
    def view(self,cap):return Quota(self,cap)
    def accounting(self):
        after=getattr(self.native,'calls',None)
        return dict(protocol=self.pid,budget=self.budget,attempted_new_Eg=self.calls,requests=self.requests,unique_successful_Eg=len(self.memo),
                    native_new_evaluations=after-self.native_before if isinstance(after,int) and isinstance(self.native_before,int) else None,geometry_refusals=self.refusals,occupations=self._occ,eri_ranks=sorted(self._ranks))
    def certify(self,x,o=None):
        # Exact same protocol/geometry/masses/policy. No accepted certificate from outside.
        self.check();x=np.ascontiguousarray(x,float);key=x.tobytes();o=self if o is None else o
        if o is not self and not (type(o) is Quota and o.parent is self):
            raise ValueError('certificate requires this session or its quota')
        if key in self.certificates:
            import copy
            # Check actual geometry/domain and native protocol even when reusing.
            o.eg(x);c=copy.deepcopy(self.certificates[key]);self.verify(x,c);c.update(exact_certificate_reuse=True,new_Eg=0,oracle_requests=1);return c
        before=self.calls;c=empirical_from_oracle(o,x,self.m,h=self.policy.h,gtol=self.policy.gtol,ctol=self.policy.ctol)
        self.check()
        c.update(version=VERSION,protocol=self.pid,geometry_bohr=x.copy(),new_Eg=self.calls-before,exact_certificate_reuse=False)
        if c.get('kind') in ('minimum','index1','higher_index'):
            import copy
            from freq_r314 import spectrum_ok
            if not spectrum_ok(c):raise ValueError('invalid Q01 spectrum')
            self._seals[key]=evidence_digest(c)
            self.certificates[key]=copy.deepcopy(c)
        return c

class Quota:
    """Stage-local quota on cache misses, with parent global cap. No fresh oracle."""
    def __init__(self,parent,cap):self.parent=parent;self.limit=min(parent.budget,parent.calls+int(cap))
    @property
    def calls(self):return self.parent.calls
    @property
    def budget(self):return self.limit
    def classify(self,x,m,gtol,ctol,h):
        p=self.parent.policy
        if not np.array_equal(m,self.parent.m) or (gtol,ctol,h)!=(p.gtol,p.ctol,p.h):
            raise ValueError('incompatible molecular certification policy')
        return self.parent.certify(x,self)
    def eg(self,x):
        self.parent.check();a=np.ascontiguousarray(x,float)
        if (a.shape,a.tobytes()) not in self.parent.memo and self.calls>=self.limit:raise BudgetExhausted('stage or global E/g budget exhausted')
        return self.parent.eg(a)

def aligned(a,b,m):
    a=np.asarray(a,float);b=np.asarray(b,float);ca=np.average(a,axis=0,weights=m);cb=np.average(b,axis=0,weights=m)
    A=a-ca;B=b-cb;u,_,vt=np.linalg.svd((B*m[:,None]).T@A);R=u@np.diag([1,1,np.linalg.det(u@vt)])@vt
    return B@R+ca

def distance(a,b,m):return norm((a-aligned(a,b,m))*np.sqrt(m)[:,None])

def minimum(session,x,relax=True):
    p=session.policy;o=session.view(p.min_budget);x=np.asarray(x,float).copy();origin=x.copy();start=o.calls;history=[];c=None
    try:
        E,g=o.eg(x)
        if relax:
            # Full MW chart, bounded local Cartesian displacement; recharting
            # not necessary for this unconstrained invariant objective. Bound
            # caps exploration; stationary status always uses FULL Cartesian g.
            def fg(q):
                z=origin+(q/session.s).reshape(origin.shape);e,gg=o.eg(z);return e,gg.ravel()/session.s
            bound=p.maxdist/np.sqrt(x.size)
            r=minimize(fg,np.zeros(x.size),jac=True,method='L-BFGS-B',bounds=[(-bound,bound)]*x.size,
                       options=dict(maxiter=p.maxiter,gtol=p.gtol/(4*np.sqrt(x.size)*np.sqrt(max(session.m))),ftol=1e-15,maxls=30))
            x=origin+(r.x/session.s).reshape(origin.shape);history.append(dict(status=int(r.status),message=str(r.message),iterations=int(r.nit)))
        c=session.certify(x,o);status='minimum' if c['kind']=='minimum' else 'minimum_unconfirmed'
    except BudgetExhausted:status='budget_exhausted'
    except GeometryDomainRejected:status='geometry_domain_rejected'
    return dict(status=status,x=x,certificate=c,history=history,new_calls=o.calls-start)

def saddle(session,x,tangent=None):
    p=session.policy;o=session.view(p.refine_budget);x=np.asarray(x,float);start=o.calls;attempts=[]
    try:
        # Leave some of a stage quota to the alternative policy when selected.
        first=Quota(session,max(1,int(p.refine_budget*.7))) if p.fallback else o
        r=molecular_refine(first,x,session.m,settings=p.opt(),tangent_cart=tangent);attempts.append(dict(policy='Q02',result=r))
        if r['success']:
            c=session.certify(r['x'],o)
            if c['kind']=='index1':
                session.verify(r['x'],c)
                return dict(status='index1',x=r['x'],certificate=c,attempts=attempts,new_calls=o.calls-start)
            r.update(status='saddle_unconfirmed',success=False,certificate=c)
        if p.fallback and o.calls<o.budget and r['status'] not in ('geometry_domain_rejected','geometry_rank_ambiguous'):
            # Legacy policy on the original fixed molecular tangent space; full
            # Cartesian verification, guarded E/g and displacement cap retained.
            ch=chart(x,session.m);red=ReducedOracle(o,x,ch.Q);Q=ch.Q
            t=None if tangent is None else Q.T@(session.s**2*np.asarray(tangent).ravel())
            def limit(z):return z*min(1.,.20/max(np.max(np.linalg.norm((Q@z).reshape(x.shape),axis=1)),1e-30))
            raw=legacy_local(red.eg,np.zeros(Q.shape[1]),'index1',tangent=t,gtol=p.gtol/(2*np.sqrt(max(session.m))),maxiter=p.maxiter,radius=p.radius,maxdist=p.maxdist,h=p.h,max_modes=p.max_modes,surrogate=False,step_limit=limit)
            z=red.unpack(np.asarray(raw['x']));c=session.certify(z,o);attempts.append(dict(policy='R22_fixed_chart_fallback',result=raw,certificate=c))
            if c['kind']=='index1':
                session.verify(z,c)
                return dict(status='index1',x=z,certificate=c,attempts=attempts,new_calls=o.calls-start)
        return dict(status=r['status'],x=r['x'],certificate=r.get('certificate'),attempts=attempts,new_calls=o.calls-start)
    except BudgetExhausted:status='budget_exhausted'
    except GeometryDomainRejected:status='geometry_domain_rejected'
    return dict(status=status,x=x,certificate=None,attempts=attempts,new_calls=o.calls-start)

def connection(session,x):
    p=session.policy;o=session.view(p.irc_budget);start=o.calls
    # A verified certificate is reusable only at the identical geometry.
    try:r=connect_molecular(o,x,session.m,p.irc(),path_tol=p.path_tol,endpoint_tol=p.identity_tol,energy_tol=p.energy_tol)
    except (BudgetExhausted,GeometryDomainRejected) as e:r=dict(status=type(e).__name__,branches=[],edges=[],error=str(e))
    r['shared_stage_new_calls']=o.calls-start
    if r['status']=='empirical_irc_agreement':
        session.verify(x,r['saddle_certificate'])
        for b in r['branches']:session.verify(b['path'][-1]['cartesian_bohr'],b['endpoint'])
        session._connections.add(evidence_digest(r))
    return r

class Network:
    def __init__(self,session):self.s=session;self.nodes=[];self.saddles=[];self.edges=[];self.ambiguities=[];self.conflicting_saddles=set()
    def register(self,bank,x,c):
        self.s.verify(x,c)
        p=self.s.policy;kind=c.get('kind')
        if kind not in ('minimum','index1') or c.get('status') not in ('empirical_complete','conditional_bound') or c.get('gradient_norm',np.inf)>p.gtol:raise ValueError('unqualified stationary point')
        member=dict(x=np.asarray(x,float),E=float(c['E']),eigenvalues=np.asarray(c['eigenvalues']),error=float(c['error_indicator']))
        matches=[];amb=[]
        for i,node in enumerate(bank):
            state=[]
            for a in node['members']:
                d=distance(member['x'],a['x'],self.s.m)
                if d>p.identity_tol:state.append('distinct');continue
                same_energy=abs(member['E']-a['E'])<=p.energy_tol
                same_spectrum=member['eigenvalues'].shape==a['eigenvalues'].shape and np.max(abs(member['eigenvalues']-a['eigenvalues']))<=max(1e-4,member['error']+a['error'])
                state.append('same' if same_energy and same_spectrum else 'ambiguous')
            if all(v=='same' for v in state):matches.append(i)
            elif not all(v=='distinct' for v in state):amb.append(i)
        if len(matches)>1 or amb:
            self.ambiguities.append(dict(kind=kind,member=member,matches=matches,ambiguous=amb));return None,False
        if matches:
            i=matches[0];bank[i]['members'].append(member);return i,False
        i=len(bank);bank.append(dict(id=i,x=member['x'],E=member['E'],kind=kind,members=[member]));return i,True
    def add_connection(self,ts,c,r):
        if r.get('status')!='empirical_irc_agreement' or len(r.get('branches',[]))!=4:return None
        if evidence_digest(r) not in self.s._connections or not np.array_equal(r['origin_bohr'],ts):
            raise ValueError('untrusted connection')
        p=self.s.policy;sid,_=self.register(self.saddles,ts,c)
        if sid is None or sid in self.conflicting_saddles:return None
        ends=[];energies=[]
        for j in (1,3):
            b=r['branches'][j];cc=b['endpoint'];i,_=self.register(self.nodes,b['path'][-1]['cartesian_bohr'],cc);ends.append(i);energies.append(cc['E'])
        if None in ends or ends[0]==ends[1] or min(c['E']-np.asarray(energies))<=0:return None
        if any(e['saddle_id']==sid for e in self.edges):
            old=next(e for e in self.edges if e['saddle_id']==sid)
            if sorted(old['ends'])!=sorted(ends):self.ambiguities.append(dict(kind='conflicting_connectivity',saddle_id=sid,ends=ends));self.edges.remove(old);self.conflicting_saddles.add(sid)
            return None
        e=dict(id=sid,ends=ends,saddle_id=sid,E_TS=float(c['E']),endpoint_E_Eh=energies,barriers_Eh=(c['E']-np.asarray(energies)).tolist(),evidence='empirical_irc_agreement');self.edges.append(e);return e
    def route(self,a,b):
        # Minimize maximum absolute electronic TS energy; not a kinetic ranking.
        if a is None or b is None or a==b:return None
        best={a:-np.inf};queue=[(-np.inf,a,[],[a])];seen=set()
        while queue:
            w,i,path,nodes=heapq.heappop(queue)
            if i in seen:continue
            seen.add(i)
            if i==b:return dict(nodes=nodes,edge_ids=path,max_TS_Eh=w,barrier_from_start_Eh=w-self.nodes[a]['E'])
            for e in self.edges:
                if i not in e['ends']:continue
                j=e['ends'][1] if e['ends'][0]==i else e['ends'][0];v=max(w,e['E_TS'])
                if v<best.get(j,np.inf):best[j]=v;heapq.heappush(queue,(v,j,path+[e['id']],nodes+[j]))
        return None
    def result(self):return dict(nodes=self.nodes,saddles=self.saddles,edges=self.edges,identity_ambiguities=self.ambiguities,identity_scope='fixed atom labels, proper mass-weighted Kabsch; no arbitrary permutation equivalence')

def warning_seeds(session,ts,irc,sid):
    """Bounded feedback from sampled transverse instability to OPTTS seeds.
    These are exploratory perturbations, NEVER an IRC or product probability.
    Only explicitly monitored paths provide warnings. Distinct sites selected
    by sampled negative Ritz magnitude, not a guarantee of physical relevance.
    """
    p=session.policy;sites=[]
    if not p.monitor_every or not p.max_warning_sites:return []
    for b in irc.get('branches',[]):
        for w in b.get('warnings',[]):
            if w.get('warning') and 'q' in w and 'mode' in w:sites.append(w)
    sites.sort(key=lambda w:w['ritz_min']);used=[];out=[]
    for w in sites:
        q=np.asarray(w['q'],float);v=np.asarray(w['mode'],float)
        if q.shape!=session.s.shape or v.shape!=q.shape or not np.isfinite(q).all() or not np.isfinite(v).all() or norm(v)<1e-12:continue
        if any(norm(q-z)<p.warning_seed_step for z in used):continue
        used.append(q)
        for sg in (-1,1):
            y=ts+((q+sg*p.warning_seed_step*v/norm(v))/session.s).reshape(ts.shape)
            out.append(dict(x=y,label=f'irc-warning-{sid}',source='IRC_transverse_warning_seed_not_connectivity',tangent=(v/session.s).reshape(ts.shape)))
        if len(used)>=p.max_warning_sites:break
    return out

def discover(session,structures,*,seeds=(),progress=None):
    """Integrated scheduler: certify endpoints, sample candidate paths, refine,
    trace immediately, append bounded neighbor seeds, preserve failures. All
    candidate stages share E/g; no claim of exhaustive global network coverage.
    """
    from itertools import combinations
    p=session.policy;net=Network(session);out=dict(version=VERSION,protocol=session.pid,status='incomplete',endpoints=[],pairs=[],attempts=[],unprocessed_seeds=0,scope='finite search on one declared PES; empirical nuclear evidence only');queue=[];seen=[];traced=[]
    def emit():
        out.update(net.result(),accounting=session.accounting())
        if progress:progress(out)
    for label,x in structures:
        r=minimum(session,x,p.relax);r['label']=str(label);r['node']=None
        if r['status']=='minimum':r['node'],_=net.register(net.nodes,r['x'],r['certificate'])
        out['endpoints'].append(r);emit()
    for label,x in seeds:queue.append(dict(label=str(label),x=np.asarray(x,float),source='input_candidate',tangent=None))
    pairs=list(combinations(range(len(out['endpoints'])),2));out['pairs_total']=len(pairs)
    for i,j in pairs[:p.max_pairs]:
        a,b=out['endpoints'][i],out['endpoints'][j];row=dict(pair=[i,j],status='unqualified_endpoints');out['pairs'].append(row)
        if a['node'] is None or b['node'] is None:emit();continue
        if a['node']==b['node']:row['status']='same_minimum';emit();continue
        A=a['x'];B=aligned(A,b['x'],session.m);q=(B-A).ravel()*session.s
        try:ch=chart((A+B)/2,session.m)
        except ValueError as e:row.update(status='midpoint_chart_invalid',reason=str(e));emit();continue
        if norm(q)<1e-10 or ch.geometry_status=='near_linear_ambiguous':row['status']='midpoint_chart_ambiguous';emit();continue
        u=q/norm(q)
        # Candidate paths in full MW Cartesian coordinates. Orthogonal offset
        # directions from internal space; retain both signs. Not relaxed MEPs.
        Z=ch.internal-u[:,None]*(u@ch.internal);U,s,_=np.linalg.svd(Z,full_matrices=False)
        offsets=[sg*p.offset*U[:,k] for k in range(min(p.offset_modes,int(np.sum(s>1e-8)))) for sg in (-1,1)] if p.offset else []
        view=session.view(p.sample_budget)
        class PathOracle:
            @property
            def calls(self):return view.calls
            def eg(self,z):
                e,g=view.eg(A+(z/session.s).reshape(A.shape));return e,g.ravel()/session.s
        # Each offset separately so a domain refusal does not lose other paths.
        generated=[];row['path_runs']=[]
        for off in [None,*offsets]:
            try:
                # path_seeds always includes the straight path; cache makes
                # repeat evaluations free; only add unique seed geometries.
                rr=path_seeds(PathOracle(),np.zeros_like(q),q,offsets=[] if off is None else [off],mesh=p.mesh,max_samples=p.samples)
                row['path_runs'].append(rr)
                for c in rr['candidates']:
                    z=A+(c['x']/session.s).reshape(A.shape)
                    if not any(distance(z,v['x'],session.m)<=p.identity_tol for v in generated):generated.append(dict(x=z,label=f'pair-{i}-{j}',source=c['source'],tangent=(q/session.s).reshape(A.shape),gradient_norm=c['gradient_norm']))
            except (BudgetExhausted,GeometryDomainRejected) as e:row['path_runs'].append(dict(status=type(e).__name__,message=str(e)))
        generated.sort(key=lambda z:z['gradient_norm']);queue.extend(generated);row['status']='seeds_generated' if generated else 'no_seed';emit()
    while queue and len(out['attempts'])<p.max_seeds and session.calls<session.budget:
        item=queue.pop(0);z=item['x']
        if any(distance(z,t,session.m)<=p.identity_tol for t in seen):continue
        seen.append(z.copy());r=saddle(session,z,item.get('tangent'));run=dict(seed=item,refinement=r,status=r['status']);out['attempts'].append(run)
        if r['status']!='index1':emit();continue
        c=r['certificate'];x=r['x'];sid,new=net.register(net.saddles,x,c);run['saddle_id']=sid
        if sid is None:run['status']='identity_ambiguous';emit();continue
        if sid in traced:run['status']='duplicate_saddle';emit();continue
        traced.append(sid);irc=connection(session,x);run['irc']=irc;run['status']=irc['status'];edge=net.add_connection(x,c,irc);run['edge_id']=None if edge is None else edge['id']
        feedback=warning_seeds(session,x,irc,sid);queue.extend(feedback);run['IRC_warning_seeds_generated']=len(feedback)
        if new and p.neighbor_step:
            w,V=np.linalg.eigh(c['projected_hessian']);Q=c['chart_Q']
            for k in np.flatnonzero(w>p.ctol)[:p.neighbor_modes]:
                for sg in (-1,1):queue.append(dict(x=x+sg*p.neighbor_step*(Q@V[:,k]).reshape(x.shape),label=f'neighbor-{sid}',source='transverse_seed_not_connectivity',tangent=c['unstable_mode']))
        emit()
    out['unprocessed_seeds']=len(queue);out['requested_routes']=[]
    for row in out['pairs']:
        i,j=row['pair'];a=out['endpoints'][i]['node'];b=out['endpoints'][j]['node'];route=net.route(a,b)
        out['requested_routes'].append(dict(pair=[i,j],route=route,direct_edge_ids=[e['id'] for e in net.edges if a is not None and b is not None and sorted(e['ends'])==sorted([a,b])]))
    out['status']='network_with_edges' if net.edges else 'no_confirmed_connection';out['coverage_limited']=True;out['pending_budget_or_caps']=bool(queue or len(pairs)>p.max_pairs or session.calls>=session.budget);out['pairs_not_processed']=max(0,len(pairs)-p.max_pairs);emit();return out


def execute(session,task,x,*,structures=(),seeds=(),progress=None):
    """Task dispatcher used by native bridge and analytic qualification."""
    if task=='adtssearch':return discover(session,structures,seeds=seeds,progress=progress)
    if task=='opt':r=minimum(session,x,True)
    elif task=='freq':
        try:c=session.certify(x,session.view(session.policy.refine_budget));r=dict(status=c['kind'],x=np.asarray(x),certificate=c)
        except (BudgetExhausted,GeometryDomainRejected) as e:r=dict(status=type(e).__name__,reason=str(e),x=np.asarray(x),certificate=None)
    elif task in ('optts','optts-connect'):
        r=saddle(session,x)
        if task=='optts-connect' and r['status']=='index1':r['irc']=connection(session,r['x']);r['status']=r['irc']['status']
    elif task=='connect':r=dict(x=np.asarray(x),irc=connection(session,x));r['status']=r['irc']['status'];r['certificate']=r['irc'].get('saddle_certificate')
    else:raise ValueError('unsupported integrated task '+task)
    r.update(version=VERSION,protocol=session.pid,accounting=session.accounting())
    if progress:progress(r)
    return r
