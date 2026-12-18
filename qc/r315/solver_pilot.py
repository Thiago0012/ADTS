"""S3. Independent fixed-density audits. No orbital step uses PCG."""
from solv_native import *
from solv_sc02 import Field,explicit_gradient
from basis_r7 import Z
from scipy.linalg import cho_solve
from time import perf_counter
sys.path.insert(0,str(root/'research/sc02'))
from pcg import pcg,precondition

def audit(case):
    src=raw/'S1'/(case+'_350.json')
    rec=json.loads(src.read_text())
    D=np.sum(rec['P'],axis=0);e=rec['els'];x=np.array(rec['x'])
    b=basis(tuple(e),'sto-3g')
    z=np.array([Z[t] for t in e],float)
    res=native.driver.JobResources(1500,work,128)
    def field(x):return Field(e,x,b,z,78.4,350,res,'dense',None,'sc02',.25,0.,None)
    S=field(x)
    E,V,meta=S.compute(D)
    G=explicit_gradient(e,x,b,z,S,D,350)
    assert abs(E-rec['out']['solvation_electrostatic'])<1e-12
    rng=np.random.default_rng(315)
    d=rng.normal(size=D.shape)
    d=(d+d.T)/norm(d+d.T)
    fd=[]
    for h in [1e-3,1e-4,1e-5]:
        de=(S.compute(D+h*d)[0]-S.compute(D-h*d)[0])/(2*h)
        fd.append(dict(h=h,delta=de-np.sum(V*d)))
    assert max(abs(a['delta']) for a in fd)<1e-8
    dr=rng.normal(size=x.shape)
    dr/=norm(dr)
    def rhs(T,body,P):
        p=T.T@P@T
        return body.response.b*(body.Vn+body.W@(p[body.i,body.j]*(1+(body.i!=body.j))))
    h=2.e-5
    left=field(x-h*dr);right=field(x+h*dr)
    dE=(right.compute(D)[0]-left.compute(D)[0])/(2*h)
    S.compute(D)
    a,T,body=S.jobs[0]
    def data(field):
        c,M,A=field.jobs[0]
        assert c.atoms==a.atoms
        return A.response.B,rhs(M,A,D)
    A0,u0=data(left);A1,u1=data(right)
    dB=(A1-A0)/(2*h);du=(u1-u0)/(2*h)
    B,u=data(S)
    left.close();right.close()
    del A0,A1
    resp=body.response
    L=min(resp.d)
    inputs=np.column_stack((u,resp.b*body.Vn,rhs(T,body,D+.1*d),du))
    t=perf_counter()
    roots=cho_solve(resp.cf,inputs,check_finite=False)
    multi=perf_counter()-t
    f=S.f
    def grad(y):return f*(-du@y+.5*y@dB@y)
    g=grad(roots[:,0])
    def energy(y):return f*(.5*y@B@y-y@u)
    stats={}
    for name in ['diagonal','atomic']:
        t=perf_counter()
        pre=precondition(B,body.owner,name)
        assembly=perf_counter()-t
        samples=[]
        for i,input_v in enumerate(inputs.T):
            t=perf_counter()
            y,trace=pcg(B,input_v,pre,f,L,norm(du),norm(dB),resp.b)
            elapsed=perf_counter()-t
            row=dict(rhs=i,seconds=elapsed,trace=trace,dy=norm(y-roots[:,i]))
            if i==0:
                delta=y-roots[:,0]
                row.update(stationary_difference=energy(y)-energy(roots[:,0]),
                    quadratic_difference=.5*f*delta@B@delta,directional_difference=grad(y)-g,
                    simplified_difference=-.5*f*u@delta)
            samples.append(row)
        stats[name]=dict(setup_s=assembly,samples=samples)
    source=dict(case=case,size=len(B),chart=a.atoms,E=E,meta=meta,lambda_lower=L,batched_s=multi,
                response_bytes=B.nbytes+resp.cf[0].nbytes,peak_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                fock_check=fd,partial_analytic=np.sum(dr*G),partial_fd=dE,partial_difference=dE-np.sum(dr*G),
                stats=stats)
    dump(out/('S3_'+case+'.json'),source)
    S.close()
    print(case,'g error',source['partial_difference'],'iterations',
          {k:[r['trace'][-1]['it'] for r in v['samples']] for k,v in stats.items()},flush=True)

if __name__=='__main__':
    for case in sys.argv[1:]:
        try:audit(case)
        except Exception:
            dump(raw/('S3_error_'+case+'.json'),dict(error=traceback.format_exc()))
            traceback.print_exc()
