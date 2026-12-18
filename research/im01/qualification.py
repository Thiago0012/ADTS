"""Additional identity and linear-rank tests. No rewriting of raw trajectories."""
import numpy as np
from numpy.linalg import norm
from integrated_r314 import distance
from freq_r314 import chart,spectrum_ok
from optts_r314 import BudgetExhausted,GeometryDomainRejected

def qualify_endpoint(s,c):
    x=np.asarray(c['geometry_bohr']);s.verify(x,c)
    if c['kind']!='minimum':return dict(status='not_minimum')
    ch=chart(x,s.m)
    center=np.average(x,axis=0,weights=s.m)
    z=x-center
    line=np.linalg.svd(z*np.sqrt(s.m)[:,None],full_matrices=False)[2][0]
    y=center+(z@line)[:,None]*line
    offset=norm((x-y)*np.sqrt(s.m[:,None]))
    row=dict(status='minimum',offset=offset,raw_dimension=c['dimension'],verified=x)
    if offset>s.policy.identity_tol or ch.geometry_status=='linear_numerical':
        row['dimension']=c['dimension'];return row
    # A nearby collinear structure may have a missing bending mode. Recompute
    # all gradients in the true linear chart. Never duplicate an eigenvalue.
    r=s.certify(y);row.update(linear=r,status='linear_unresolved')
    if r['kind']!='minimum':return row
    s.verify(y,r)
    de=abs(c['E']-r['E'])
    row.update(delta_E=de,dimension=r['dimension'])
    if (r['dimension']==3*len(y)-5 and r['geometry_status']=='linear_numerical'
            and de<=s.policy.energy_tol and r['gradient_norm']<=s.policy.gtol):
        row.update(verified=y,status='linear_minimum')
    return row

def full_transverse(s,irc,a):
    """Revisit the full complement at coarse monitor stations for d<=6.
    Probes take place after propagation, without altering integration history.
    """
    from irc_r314 import MassOracle,transverse_probe
    from dataclasses import replace
    x=np.array(irc['origin_bohr'])
    dimension=irc['saddle_certificate']['dimension']
    if dimension>6:
        a['coverage']='sampled_only'
        return True
    o=MassOracle(s,x,s.m,s.policy.rigid_tol)
    cfg=replace(s.policy.irc(),monitor_modes=5)
    a['coverage']='full_at_monitors'
    extra=a['additional_probes']=[]
    for t in irc['branches'][::2]:
        pts=t['path']
        stations=t['warnings'] or [pts[len(pts)//2]]
        for p in stations:
            if p.get('dimension') is not None and p.get('sampled')==p['dimension']:continue
            q=np.array(p['q'])
            _,g=o.eg(q)
            if norm(g)<1.e-15:return False
            rec=transverse_probe(o,q,-g/norm(g),cfg)
            rec.update(sign=t['sign'],arc=p['arc'],q=q)
            extra.append(rec)
            if rec.get('warning') or rec.get('dimension')!=rec.get('sampled'):return False
    return True

def audit(s,irc):
    p=s.policy
    a=dict(status='unconfirmed',endpoints=[],supported=False)
    if irc['status']!='empirical_irc_agreement' or len(irc['branches'])!=4:return a
    x=np.asarray(irc['origin_bohr']);c=irc['saddle_certificate'];s.verify(x,c)
    if c['kind']!='index1':return a
    for t,(sign,lev) in zip(irc['branches'],[(-1,0),(-1,1),(1,0),(1,1)],strict=True):
        if (t['sign'],t['level'])!=(sign,lev) or t['status']!='stationary_zone':return a
        path=t['path'];E=[f['E'] for f in path]
        if not np.array_equal(path[0]['cartesian_bohr'],x) or len(path)<3 or not np.all(np.diff(E)<0):return a
        end=t['endpoint']
        if not np.array_equal(path[-1]['cartesian_bohr'],end['geometry_bohr']):
            if (not t.get('terminal_offset') or end['dimension']!=3*len(s.m)-5
                or distance(path[-1]['cartesian_bohr'],end['geometry_bohr'],s.m)>p.identity_tol
                or abs(E[-1]-end['E'])>p.energy_tol):return a
        if any(b.get('warning') for b in t['warnings']):a['status']='transverse_review';return a
        try:r=qualify_endpoint(s,end)
        except (BudgetExhausted,GeometryDomainRejected) as e:
            a['status']=type(e).__name__;return a
        a['endpoints'].append(r)
        if r['status'] not in ('minimum','linear_minimum'):return a
    ends=a['endpoints']
    for i in (0,2):
        u,v=ends[i:i+2]
        if u['dimension']!=v['dimension'] or distance(u['verified'],v['verified'],s.m)>p.identity_tol:return a
        a1,a2=[ends[j].get('linear',irc['branches'][j]['endpoint']) for j in (i,i+1)]
        if abs(a1['E']-a2['E'])>p.energy_tol or max(a1['E'],a2['E'])>=c['E']:return a
    if distance(ends[1]['verified'],ends[3]['verified'],s.m)<=p.identity_tol:return a
    try:
        if not full_transverse(s,irc,a):
            a['status']='transverse_review'
            return a
    except (BudgetExhausted,GeometryDomainRejected) as e:
        a['status']=type(e).__name__
        return a
    a.update(supported=True,status='verified')
    return a
