"""Unbiased native samples. Chemical distances are suggestions in bohr."""
import numpy as np
from numpy.linalg import norm
from integrated_r314 import aligned,distance
from advanced import controlled,GeometryDomainRejected
from optts_r314 import ReducedOracle,full_hessian,unit
from freq_r314 import chart
from internal_chart import Internal

def ids(m):
    return [a['id'] for a in m['atoms']]

def product(m):
    return np.array([m['product'][i] for i in ids(m)],float)

def safe(x):
    return np.isfinite(x).all() and all(norm(v-w)>.35 for i,v in enumerate(x) for w in x[:i])

def descriptors(x,m):
    values=[];rows=[];weights=[]
    for g in m.get('goals',[]):
        i,j=map(ids(m).index,g['pair'])
        u=x[i]-x[j];r=norm(u);r0=g['r_bohr']
        d=np.zeros_like(x);d[i]=u/r;d[j]=-d[i]
        c=1/(1+(r/r0)**6)
        values.extend([(r-r0)/r0,c-.5])
        rows.extend([d.ravel()/r0,-6*c*(1-c)/r*d.ravel()])
        weights.extend([g['weight']]*2)
    return np.array(values),np.array(rows).reshape(-1,x.size),np.array(weights)

def advance(x,Q,p,els):
    try:
        v=Internal(x,Q,els).invert(p)[0]
        if norm(v)<=.2 and norm((Q@v).reshape(x.shape),axis=1).max()<=.2:
            return x+(Q@v).reshape(x.shape),'wilson'
    except (ValueError,np.linalg.LinAlgError):pass
    return x+(Q@p).reshape(x.shape),'affine'

def directed(x,m,mass,n=6):
    y=x.copy();els=[a['element'] for a in m['atoms']]
    hist=[]
    for _ in range(n):
        r,J,w=descriptors(y,m)
        Q=chart(y,mass).Q
        A=np.sqrt(w)[:,None]*(J@Q)
        p=np.linalg.lstsq(np.vstack((A,.1*np.eye(A.shape[1]))),
                          np.r_[-np.sqrt(w)*r,np.zeros(A.shape[1])],rcond=1e-9)[0]
        p*=min(1.,.2/max(norm(p),norm((Q@p).reshape(y.shape),axis=1).max(),1e-12))
        if norm(p)<1e-9:break
        z,method=advance(y,Q,p,els)
        if not safe(z) or norm(np.sqrt(w)*descriptors(z,m)[0])>=norm(np.sqrt(w)*r):break
        hist.append(dict(x=z,retraction=method,increment=norm(p)))
        y=z
    return y,hist

def paths(x,m,mass):
    p=aligned(x,product(m),mass)
    routes={'cartesian':lambda t:(1-t)*x+t*p}
    if 'torsion' not in m or len(x)!=4:return routes
    a,i,j,b=map(ids(m).index,m['torsion'])
    axis=unit(x[j]-x[i])
    def radial(y):
        u,v=y[a]-y[i],y[b]-y[j]
        e=unit(y[j]-y[i])
        h,k=u@e,v@e
        f,g=u-h*e,v-k*e
        return np.array([norm(y[j]-y[i]),h,k,norm(f),norm(g),
                         np.arctan2(np.cross(unit(f),unit(g))@e,unit(f)@unit(g))])
    r,q=radial(x),radial(p)
    delta=np.angle(np.exp(1j*(q[-1]-r[-1])))
    f=unit(x[a]-x[i]-axis*r[1]);g=np.cross(axis,f)
    def point(t,d):
        l,h,k,u,v,_=(1-t)*r+t*q
        def ray(phi):return np.cos(phi)*f+np.sin(phi)*g
        y=x.copy();y[j]=x[i]+l*axis
        y[a]=y[i]+h*axis+u*ray(-t*d/2)
        y[b]=y[j]+k*axis+v*ray(r[-1]+t*d/2)
        return y
    for name,d in [('short',delta),('long',delta-np.copysign(2*np.pi,delta))]:
        routes[name]=lambda t,d=d:point(t,d)
    return routes

def generate(s,x,m,records):
    masses=s.m;els=s.native.els
    def sample(origin,y,tangent,**meta):
        a=dict(origin=origin,x=y,mode=None,score=0.,accepted=False,**meta)
        records.append(a)
        if not safe(y):a.update(reason='collision');return a
        Q=chart(y,masses).Q
        v=Q.T@(s.s**2*tangent.ravel())
        if norm(v)<1e-9:a.update(reason='zero_tangent');return a
        v=unit(v);a['mode']=(Q@v).reshape(y.shape)
        start=s.calls
        try:
            E,G=controlled(s,y)
            g=Q.T@G.ravel();perp=g-v*(v@g)
            a.update(E0=E,g0=g,perpendicular=norm(perp))
            p=-perp*min(1.,.095/max(norm(perp),1e-15))
            if norm(p)>1e-6:
                z,method=advance(y,Q,p,els)
                if safe(z):
                    e1,G1=controlled(s,z)
                    a.update(trial_E=e1,retraction=method,trial_x=z)
                    if e1<E and norm(Q.T@G1.ravel())<norm(g):E,G,y=e1,G1,z
            desc=descriptors(y,m)[0]
            novelty=1.
            for b in records[:-1]:
                if not b['accepted']:continue
                dist=distance(y,b['x'],masses)
                novelty=min(novelty,dist/.15)
                u=b['mode']
                if dist<.002 and norm(desc-b['descriptors'])<.01:
                    # Rotate the second direction with the same proper rotation as its geometry.
                    w=masses[:,None];B=b['x'];Y=y-np.average(y,0,weights=masses)
                    L,_,R=np.linalg.svd(B.T@(w*Y))
                    L[:,-1]*=np.linalg.det(L@R)
                    if abs(np.sum(w*a['mode']*(u@L@R)))>.99:
                        a.update(reason='duplicate',duplicate_of=b['origin']);return a
            gain=1-norm(Q.T@G.ravel())**2/max(g@g,1e-25)
            a.update(E=E,g_cart=G,x=y,descriptors=desc,novelty=novelty,
                     score=float(np.clip(gain,-1,1)+.2*novelty-.05*(s.calls-start)/2),
                     accepted=True,reason='eligible')
        except GeometryDomainRejected as e:a.update(reason=str(e))
        finally:a['cost']=s.calls-start
        return a
    if m['source']=='pair':
        try:routes=paths(x,m,masses)
        except ValueError as err:
            if str(err)!='undefined direction':raise
            records.append(dict(origin='torsion',x=x,mode=None,score=0.,accepted=False,reason='undefined axis'))
            routes=paths(x,{k:v for k,v in m.items() if k!='torsion'},masses)
        for name,path in routes.items():
            if 'route' in m and name!=m['route']:continue
            nodes=[]
            for t in (.25,.5,.75):
                a=sample(name,path(t),path(t+.0001)-path(t-.0001),fraction=t)
                if a['accepted']:nodes.append(a)
            if nodes:
                best=max(nodes,key=lambda a:a['E'])
                for a in nodes:
                    if a is not best:a.update(accepted=False,reason='lower_sample')
    if m.get('goals'):
        y,hist=directed(x,m,masses)
        sample('goals',y,y-x,steps=hist)
    elif m['source']=='reactant':
        if len(x)==4 and np.count_nonzero(masses==max(masses))==1:
            center=max(range(4),key=lambda i:masses[i])
            ix=[i for i in range(4) if i!=center]
            a,b,c=x[ix];normal=np.cross(a-b,c-b)
            if norm(normal)<1e-10:return
            n=unit(normal)
            y=x.copy();y[center]-=n*((x[center]-a)@n)
            for j in ix:
                if norm(y[j]-y[center])>1e-12:
                    y[j]=y[center]+unit(y[j]-y[center])*norm(x[j]-x[center])
            sample('planar',y,y-x)
        Q=chart(x,masses).Q
        H,_=full_hessian(ReducedOracle(s,x,Q),np.zeros(Q.shape[1]),s.policy.h)
        w,U=np.linalg.eigh(H)
        for sign in (-1,1):
            y,method=advance(x,Q,sign*.19*U[:,0],els)
            sample('low_mode',y,y-x,sign=sign,curvature=w[0],generator=method)

def target(m,x,b,mass):
    """Only on audited connections. Both directions, fixed labels."""
    if not b.get('connected') or not (m.get('goals') or 'product' in m):
        return dict(match=False,reason='missing evidence or objective')
    ends=[np.asarray(b['audit']['endpoints'][i]['verified']) for i in (1,3)]
    trials=[]
    for R,P in [ends,ends[::-1]]:
        dr=distance(x,R,mass)
        dp=distance(product(m),P,mass) if 'product' in m else None
        errors=descriptors(P,m)[0][::2]
        ok=dr<=.002 and (dp is None or dp<=.002) and np.all(abs(errors)<=.05)
        trials.append(dict(match=bool(ok),R=dr,P=dp,relative_errors=errors))
    return dict(match=any(a['match'] for a in trials),trials=trials)
