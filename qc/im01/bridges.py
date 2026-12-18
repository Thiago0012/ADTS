"""Predeclared local bridge hypotheses. No constrained extremum is called a TS."""
from native_cases import *
from optts_metric_r314 import unit
from itertools import combinations

def geom(element,anion=False):
    # Indices 0..2 first Si, donor O and transferred H; 9..11 acceptor M,
    # leaving O and its original H. No identity swaps.
    Si=np.array([-.83,-1.40,0.])
    D=np.zeros(3);M=np.array([1.27,1.50,0.])
    L=np.array([2.52,0.,0.])
    points=[('Si',*Si),('O',*D),('H',1.26,-.06,0.)]
    def substituent(center,v,length):
        O=center+length*v
        a=unit(np.cross(v,np.array([.3,.2,1.])))
        H=O+.966*(.38*v+np.sqrt(1-.38**2)*a)
        points.extend([('O',*O),('H',*H)])
    def cone(origin,axis,offset,length):
        u=unit(axis);b=np.array([0.,0.,1.]);a=np.cross(b,u)
        for k in range(3):
            t=k*2*np.pi/3+offset
            vec=-u/3+np.sqrt(8/9)*(a*np.cos(t)+b*np.sin(t))
            substituent(origin,vec,length)
    cone(Si,D-Si,.45,1.63)
    points.extend([(element,*M),('O',*L),('H',2.82,-.92,0.)])
    if element=='Si' or anion:
        for k in range(3):
            t=.4+2*np.pi*k/3
            substituent(M,np.array([.9*np.cos(t),np.sqrt(.19),.9*np.sin(t)]),1.63 if element=='Si' else 1.77)
    else:
        for sign in [1,-1]:
            substituent(M,np.array([0.,.56,sign*np.sqrt(1-.56**2)]),1.74)
    x=np.array([t[1:] for t in points]);p=np.zeros_like(x)
    p[2]=[.42,0.,0.]
    p[9:]=[-.18,-.15,0.]
    p[10:12]=[.27,-.12,0.]
    for sign in [-1,0,1]:
        y=x+sign*p
        d=sorted((norm(y[i]-y[j]),i,j) for i,j in combinations(range(len(y)),2))
        if d[0][0]<.75:raise ValueError(d[:3])
    return points,p

def screen(name,element,anion=False):
    geom0,p=geom(element,anion)
    charge=-1 if anion else 0
    inp=spec(geom0,charge,budget=12,task='ENGRAD')
    dest=raw/'bridge'/name
    def act(d,s,x):
        d['points']=[];d['origin']=x;d['delta_A']=p
        ch=chart(x,s.m);q=ch.Q.T@((p/.529177210903).ravel()*ch.scale**2)
        a=unit(q);v=(ch.Q@a).reshape(x.shape)
        for t in [0.,.003,-.003,.0015,-.0015,-.4,.4]:
            y=x+t*v;e,g=s.eg(y)
            d['points'].append(dict(t=t,E=e,gR=norm(g),slope=np.sum(g*v),x=y,
                r_MD=norm(y[9]-y[1]),r_ML=norm(y[9]-y[10]),r_DH=norm(y[1]-y[2]),r_LH=norm(y[10]-y[2])))
        d['curvature']=[]
        for i in (1,3):
            c,u,w=d['points'][0],d['points'][i],d['points'][i+1]
            h=u['t']
            d['curvature'].append(dict(step=h,from_gradient=(u['slope']-w['slope'])/(2*h),
                from_energy=((u['E']-c['E'])+(w['E']-c['E']))/h**2,first=(u['E']-w['E'])/(2*h)))
        d.update(status='direction_only')
    if not (dest/'data.json').exists():run('bridge/'+name,inp,Policy(min_pair_bohr=.35),12,act)

if __name__=='__main__':
    for key in sys.argv[1:]:
        screen(key,'Si' if key=='SiOSi' else 'Al',key=='SiOAl_anion')
