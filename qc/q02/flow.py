"""Independent validation using the same PES, separate oracle and fixed DOP853 tableau."""
from identity import *
from reference import examine
from scipy.integrate import DOP853
from irc_r314 import polyline_distance
import itertools
def segment(r,ev,x,ch):
    irc=result(raw/'G2/direct')['irc']
    b=irc['branches'][1]
    path=b['path']
    i=min(range(len(path)),key=lambda j:abs(path[j]['arc']-.64))
    q=np.array(path[i]['q'])
    r.update(index=i,arc0=path[i]['arc'],branch=1)
    def field(z):
        y=x+(z/ch.scale).reshape(x.shape)
        return -ev(y)[1]/ch.scale
    def integrate(dt):
        z=q.copy()
        rows=[z]
        for _ in range(round(4/dt)):
            k=[]
            for j in range(len(DOP853.B)):
                stage=z+dt*sum((DOP853.A[j,l]*k[l] for l in range(j)),np.zeros_like(z))
                k.append(field(stage))
            z=z+dt*(DOP853.B@np.array(k))
            rows.append(z)
        return np.array(rows)
    a=integrate(2.)
    b=integrate(1.)
    r.update(coarse=a,fine=b,refinement=max(norm(a-b[::2],axis=1)))
    # Test reference points against all measured chords. Reverse comparison
    # restricted to the overlap along the portion of flow integrated here.
    candidates=np.array([p['q'] for p in path[i:]])
    def nearest(v,P):
        d=np.diff(P,axis=0)
        t=np.clip(np.sum(d*(v-P[:-1]),axis=1)/np.sum(d*d,axis=1),0,1)
        z=P[:-1]+d*t[:,None]
        k=np.argmin(norm(z-v,axis=1))
        return k,z[k]
    k,end=nearest(b[-1],candidates)
    r['deviation']=polyline_distance(b,[*candidates[:k+1],end])
    r['arc_end']=path[i+k]['arc']+norm(end-candidates[k])
    r['forward']=max(norm(nearest(v,candidates)[1]-v) for v in b)
    r['rigid_max']=max(p['rigid'] for p in r['points'])

def launch_test(r,ev,x,ch):
    water=r['label'].startswith('water')
    c=cert('WT' if water else 'TS')
    S=ch.scale
    Q=np.array(c['chart_Q'])
    v=np.array(c['mass_weighted_modes'])[:,0]
    u=S[:,None]*Q
    w,L=np.linalg.eigh(c['projected_hessian'])
    def eg(q):return ev(x+(q/S).reshape(x.shape))[1]/S
    g=eg(0*v)
    def curve(h):
        t=(eg(h*v)+eg(-h*v)-2*g)/h**2
        W=u@L[:,1:]
        return -W@((W.T@t)/(w[1:]-2*w[0]))
    a=curve(.003);b=curve(.003/np.sqrt(2))
    r.update(curvature=b,delta=norm(b-a),tests=[])
    for sign,kick in itertools.product([-1,1],[.015,.0075]):
        for curved in [False,True]:
            acc=b if curved else 0*v
            z=sign*kick*v+.5*kick**2*acc
            y=eg(z);d=sign*v+kick*acc
            st=dict(sign=sign,kick=kick,curved=curved,tangent_error=norm(d/norm(d)+y/norm(y)),gradient=y)
            if sign==1 and curved:
                zz=mapped(x+(z/S).reshape(x.shape))
                gg=ev(zz)[1]/S
                st['rot_dg']=norm(gg.reshape(x.shape)-y.reshape(x.shape)[[0,2,3,1]]@rot.T)
            r['tests'].append(st)

if __name__=='__main__':
    examine('segment',seed('TS').replace('FREQ','ENGRAD'),segment)
    examine('launch',seed('TS').replace('FREQ','ENGRAD'),launch_test)
