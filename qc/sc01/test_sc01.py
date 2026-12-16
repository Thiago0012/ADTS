"""Local deterministic tests of the chart and the variational surface."""
import itertools
import tempfile
from native import *
from surface_sc01 import gram, interaction, exposure, unit
from frame_sc01 import CubicFrame
from solvent_r28 import Cavity, SolvationField
from solvent_r16 import explicit_gradient
from scipy.special import erf
from scipy.linalg import eigvalsh


def norm(g):
    return np.linalg.norm(g,axis=1).max()


def frames():
    rng = np.random.default_rng(51)
    tests = []
    for case in ('H2O_HF_590','NH3_PBE0_974','Si_HF_974','Si_B_HF_590','SN2_HF_974'):
        d=driver.parse(HERE/'inputs'/(case+'.inp'))
        els=d['elements']
        x=np.asarray(d['geometry'])
        frame=CubicFrame.choose(els,x)
        # A cubic invariant, sensitive to all derivatives of the axes.
        def run(x,fr):
            y,_=fr.evaluate(x)
            return np.sum(np.cos(y)),fr.pullback(x,-np.sin(y))
        for edit in (0.,.03):
            z=x+edit*rng.normal(size=x.shape)
            e,g=run(z,frame)
            err=[]
            for order in itertools.permutations(frame.group):
                p=np.arange(len(els))
                p[list(frame.group)]=order
                xt=z[p]@Q.T+1.
                ep,gp=run(xt,CubicFrame.choose(els,xt))
                err.append(max(abs(e-ep),norm(g[p]@Q.T-gp)))
            de=[]
            for u in np.eye(z.size).reshape((-1,len(z),3)):
                de.append(abs((run(z+u*1.e-5,frame)[0]-run(z-u*1.e-5,frame)[0])/2.e-5-np.sum(g*u)))
            v,w=rng.normal(size=(2,)+x.shape)
            def hv(h):
                return (run(z+h*1.e-5,frame)[1]-run(z-h*1.e-5,frame)[1])/2.e-5
            asym=abs(np.sum(hv(v)*w-hv(w)*v))
            assert max(err)<1.e-11 and max(de)<1.e-8 and asym<1.e-6
            tests.append(dict(case=case,noise=edit,permutations=len(err),error=max(err),
                              fd_full=max(de),bilinear_asymmetry=asym))
    for els in (['H'],['H']*2,['H','H','O'],['N','H','H','H'],['O']*4):
        x=np.zeros((len(els),3))
        x[:,0]=np.arange(len(els))
        x[-1,1]=1.e-6
        try:CubicFrame.choose(els,x)
        except ValueError:continue
        raise AssertionError(els)
    return tests


def sphere(res):
    rows=[]
    radius=3.
    eps=78.4
    f=1.-1./eps
    for n in (350,590,974):
        cav=Cavity(np.zeros((1,3)),np.array([radius]),n,res,scheme='sc01')
        u,a,c=unit(n)
        assert min(c)>0 and abs(sum(a)-1)<1e-12
        for t in (0.,.25,.50,.75,.85):
            def source(t):
                h=cav.p-np.array([0.,0.,t*radius])
                d=np.linalg.norm(h,axis=1)
                v=erf(d/(np.sqrt(2)*cav.s))/d
                q,r=cav.solve(-f*v)
                dv=h[:,2]*(v-np.sqrt(2/np.pi)*np.exp(-.5*(d/cav.s)**2)/cav.s)/d**2
                return .5*q@v, q@dv, r
            e,g,r=source(t)
            l=np.arange(256)
            coeff=(eps-1)*(l+1)/(l+eps*(l+1))
            exact=-np.sum(coeff*t**(2*l))/(2*radius)
            gx=-np.sum(l[1:]*coeff[1:]*t**(2*l[1:]-1))/radius**2
            fd=(source(t+1e-5/radius)[0]-source(t-1e-5/radius)[0])/2e-5
            assert abs(fd-g)<1e-8 and (t!=0 or abs(e-exact)<1e-12)
            rows.append(dict(n=n,t=t,E=e,g=g,FD=fd,exact=exact,g_exact=gx,
                scaled=-f/(2*radius*(1-t*t)),residual=r,min_c=min(c)))
    return rows


def field_tests(res):
    els=('O','H','H')
    x=np.array([[.04,0.,0.],[1.25,.08,1.2],[-1.45,.1,1.1]])
    z=np.array([8.,1.,1.])
    b=driver.basis(els,'sto-3g')
    n=350
    def field(y,eps=78.4,solver='dense'):
        return SolvationField(els,y,b,z,eps,n,res,solver,scheme='sc01')
    rng=np.random.default_rng(911)
    D=np.eye(len(b[0]))*1.3
    a=rng.normal(size=D.shape)
    a=(a+a.T)/2
    u=rng.normal(size=x.shape)
    u/=np.linalg.norm(u)
    h=1e-5
    sol=field(x)
    try:
        e,V,m=sol.compute(D)
        df=(sol.compute(D+h*a)[0]-sol.compute(D-h*a)[0])/(2*h)
        err=abs(df-(a*V).sum())
        assert err<1e-8
        g,parts=explicit_gradient(els,x,b,z,sol,D,n,True)
        q=sol.reaction_state(D).charge
        M=sol.cav.matrix
        assert np.array_equal(M,M.T)
        eig=eigvalsh(M)
        assert min(eig)>0
        sc=sol.cav.scale
        scaled=eigvalsh(sc[:,None]*M*sc[None,:])
        tests=[]
        for sign in (1,-1):
            tmp=field(x+sign*h*u)
            try:
                ep=tmp.compute(D)[0]
                tests.append(np.array([ep,q@tmp.reaction_state(D).potential,
                                  .5*q@tmp.cav.matvec(q)/tmp.f]))
            finally:tmp.close()
        fd=(tests[0]-tests[1])/(2*h)
        analytic=np.array([(u*gg).sum() for gg in
            (g,parts['nuclear']+parts['electronic'],parts['interaction']+parts['exposure'])])
        assert max(abs(fd-analytic))<1e-7
        cg=field(x,solver='cg')
        try:
            ec,vc,mc=cg.compute(D)
            assert abs(e-ec)<1e-9 and abs(V-vc).max()<1e-9
        finally:cg.close()
        vac=field(x,1.)
        try:
            e0,V0,_=vac.compute(D)
            assert e0==0 and not V0.any() and not explicit_gradient(els,x,b,z,vac,D,n).any()
        finally:vac.close()
        return dict(fock_error=err,derivatives=['total','q_dv','q_dA_q_over_2f'],
                    fd=fd.tolist(),analytic=analytic.tolist(),cond=eig[-1]/eig[0],scaled_cond=scaled[-1]/scaled[0],
                    cg_delta_E=ec-e,cg_max_dV=abs(V-vc).max(),cg_residual=mc['surface_residual'],
                    epsilon1='PASS')
    finally:sol.close()


if __name__=='__main__':
    set_num_threads(2)
    with tempfile.TemporaryDirectory(dir=sys.argv[1]) as tmp, threadpool_limits(2):
        res=driver.JobResources(1600,Path(tmp),128)
        results=dict(chart=frames(),sphere=sphere(res),field=field_tests(res))
        p=Path(sys.argv[1])/'mathematics.json'
        with p.open('x') as f:json.dump(results,f,indent=2,allow_nan=False)
