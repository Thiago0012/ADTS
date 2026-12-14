"""Real-Numba continuum regression and sample timings; not external validation."""
import bootstrap_r12
import json,time,tempfile,os
from pathlib import Path
import numpy as np
from numba import set_num_threads,config
from threadpoolctl import threadpool_limits
from basis_r7 import basis,Z
from solvent_gradient_r5 import electron_gradient as old_kernel
from solv_kernel_r15 import electron_gradient as new_kernel
from solvent_r12 import BlockField
from solvent_derivative_r11 import explicit_gradient as old_gradient
from solvent_r15 import explicit_gradient as new_gradient, SolvationField
from gradient_r14 import gradient as old_molecular
from gradient_r15 import gradient as new_molecular
from resources_r7 import Resources
from input_r15 import parse,read_xyz
from input_r13 import parse as legacy_parse

def check(a,b,tol=1e-10):
    err=float(np.max(np.abs(np.asarray(a)-np.asarray(b))))
    assert err<tol,(err,tol)
    return err

def timed(fn,*args,**kw):
    t=time.perf_counter();v=fn(*args,**kw);return v,time.perf_counter()-t

def main():
    assert not config.DISABLE_JIT
    results={};rng=np.random.default_rng(1729);threads=min(4,config.NUMBA_NUM_THREADS)
    set_num_threads(threads)
    with tempfile.TemporaryDirectory() as td,threadpool_limits(limits=1):
        td=Path(td);res=Resources(1200,td,64)
        prefix='! HF STO-3G ENGRAD';suffix='\n* xyz 0 1\nH 0 0 0\nH 0 0 .74\n*\n'
        a=td/'a.inp';b=td/'b.inp';a.write_text(prefix+' ADTS-SOLV(Water)'+suffix);b.write_text(prefix+'\n%solvent\n model ADTS\n solvent water\n surface_n 200\n surface_scheme fibonacci\n surface_width .25\n surface_gamma 0.0\n solver auto\nend'+suffix)
        d=parse(a);ref=legacy_parse(b);keys=['dielectric','surface_n','surface_scheme','surface_width','surface_gamma','solver','radii'];assert all(d[k]==ref[k] for k in keys);assert d['solvation']['profile']=='water-gc1-2026.1'
        for bad in ('ADTS-SOLV(Ethanol)','ADTS-SOLV(Water) ADTS-SOLV(Water)','SMD(Water)'):
            a.write_text(prefix+' '+bad+suffix)
            try:parse(a);raise AssertionError('accepted '+bad)
            except ValueError:pass
        a.write_text(prefix+' ADTS-SOLV(Water)\n%solvent\n dielectric 2\nend'+suffix)
        try:parse(a);raise AssertionError('accepted conflict')
        except ValueError:pass
        a.write_text(prefix+' ADTS-SOLV(Water)\n%solvent\n surface_n 74\nend'+suffix);assert parse(a)['solvation']['profile'].endswith('-custom')
        results['input']='PASS';print('input PASS',flush=True)
        els=['O','H'];x=np.array([[.1,.2,.3],[1.7,.4,-.2]]);z=np.array([Z[e] for e in els],float);bas=basis(tuple(els),'6-31g(d,p)-6d');n=len(bas[0]);D=rng.normal(size=(n,n));D=(D+D.T)*.03
        for solver in ('dense','cg'):
            fld=BlockField(els,x,bas,z,78.4,24,res,solver,None,'fibonacci',.25,.0001)
            try:
                g0,t0=timed(old_gradient,els,x,bas,z,fld,D,24)
                newfield=SolvationField(els,x,bas,z,78.4,24,res,solver,None,'fibonacci',.25,.0001)
                try:
                    e0,v0,_=fld.compute(D);e1,v1,_=newfield.compute(D);check(e0,e1,1e-12);check(v0,v1,1e-12);assert newfield.reaction_state(D) is newfield.reaction_state(D.copy())
                    g1,t1=timed(new_gradient,els,x,bas,z,newfield,D,24)
                finally:newfield.close()
                err=check(g0,g1);check(g1.sum(0),0.);set_num_threads(1);g2=new_gradient(els,x,bas,z,fld,D,24);set_num_threads(threads);check(g1,g2,1e-14)
                fd=np.empty_like(x);h=1e-4
                for i in range(x.size):
                    vals=[]
                    for sign in (-1,1):
                        xx=x.copy();xx.flat[i]+=sign*h;f=BlockField(els,xx,bas,z,78.4,24,res,solver,None,'fibonacci',.25,.0001)
                        try:vals.append(f.compute(D)[0])
                        finally:f.close()
                    fd.flat[i]=(vals[1]-vals[0])/(2*h)
                results['fixed_density_'+solver]=dict(max_abs_delta=err,fd_error=check(g1,fd,2e-6),translation=float(np.max(abs(g1.sum(0)))));print(solver,results['fixed_density_'+solver],flush=True)
            finally:fld.close()
        els=['O','H','H'];x=np.array([[0.,0.,0.],[1.8,0.,0.],[-.45,1.74,0.]]);kw=dict(name='sto-3g',method='pbe0',grid=(24,10,16),dielectric=78.4,surface_n=74,res=res,chol_tol=1e-9)
        (e0,g0),t0=timed(old_molecular,els,x,**kw);(e1,g1),t1=timed(new_molecular,els,x,**kw)
        results['h2o_pbe0']=dict(E=e1['E'],energy_error=check(e0['E'],e1['E'],1e-12),gradient_error=check(g0,g1),old_s=t0,new_s=t1);print('H2O',results['h2o_pbe0'],flush=True)
        rc=Path(os.environ.get('ADTS_R15_RC',str(Path(__file__).resolve().parents[1]/'R12/examples/Rota_C/RC.xyz')))
        if not rc.is_file():
            results['rota_c_sample']='SKIPPED: supply ADTS_R15_RC pointing to authorized RC.xyz';print(json.dumps(results,indent=2),flush=True);return
        els,x=read_xyz(rc);bas=basis(tuple(els),'6-31+g(d,p)-6d');n=len(bas[0]);D=rng.normal(size=(n,n));D=(D+D.T)*.02
        from surface_r11 import geometry,radius_values
        p,owner,s,_=geometry(x,radius_values(els),200);ix=np.linspace(0,len(p)-1,24,dtype=int);p=p[ix];owner=owner[ix];s=s[ix];q=rng.normal(size=len(p))*.005
        g0,t0=timed(old_kernel,x,*bas,p,s,owner,q,D);set_num_threads(1);g1,t1=timed(new_kernel,x,*bas,p,s,owner,q,D,block=24,res=res);set_num_threads(threads);g4,t4=timed(new_kernel,x,*bas,p,s,owner,q,D,block=24,res=res)
        results['rota_c_sample']=dict(nbasis=n,npoints=len(p),threads=threads,gradient_error=check(g0,g4),thread_error=check(g1,g4,1e-14),serial_old_s=t0,new_1thread_s=t1,new_parallel_s=t4,speedup=t0/t4);print('Rota C sample',results['rota_c_sample'],flush=True)
    print(json.dumps(results,indent=2),flush=True)
if __name__=='__main__':main()
