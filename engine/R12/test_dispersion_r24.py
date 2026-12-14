"""Molecular R24 integration checks. D3 dependency is not emulated."""
import bootstrap_r12
import json,os,sys,time,tempfile,traceback
from pathlib import Path
import numpy as np
from numba import set_num_threads
from threadpoolctl import threadpool_limits
from resources_r12 import JobResources
from dispersion_r24 import specification,evaluate
from gradient_r24 import gradient
from engine_r24 import scf
from gradient_r23 import gradient as base_gradient


def main():
    set_num_threads(2);dest=Path(os.environ['ADTS_DISP_RESULTS']);records={}
    def save():dest.write_text(json.dumps(records,indent=2)+'\n')
    # Geometry-only exact finite differences, permutation and rigid motion on water dimer and Si(OH)4.
    w=np.array([[0,0,0],[1.43,0,1.1],[-1.43,0,1.1]])
    e=('O','H','H','O','H','H');x=np.concatenate([w,w+np.array([5.4,.3,.4])]);spec=specification('pbe',dispersion='d2')
    d,g=evaluate(e,x,spec);h=1e-4;fd=np.zeros_like(g)
    for i in range(x.size):
        v=np.zeros_like(x);v.flat[i]=h;fd.flat[i]=(evaluate(e,x+v,spec)[0]-evaluate(e,x-v,spec)[0])/(2*h)
    q,_=np.linalg.qr(np.random.default_rng(31).normal(size=(3,3)));xr=x@q+np.array([2.,-4.,1.]);dr,gr=evaluate(e,xr,spec);order=[3,5,4,0,2,1];dp,gp=evaluate(tuple(e[i] for i in order),x[order],spec)
    r=dict(dispersion_Eh=d,fd_max_error=float(np.max(abs(g-fd))),net_force=float(np.linalg.norm(g.sum(0))),rotation_E_error=abs(dr-d),rotation_g_error=float(np.max(abs(gr-g@q))),permutation_E_error=abs(dp-d),permutation_g_error=float(np.max(abs(gp-g[order]))))
    r['passed']=max(r[k] for k in r if k not in ('dispersion_Eh',))<1e-8;records['d2_dimer_isolated']=r;save();print('ISOLATED',r,flush=True)
    # Invalid protocols must fail, including missing optional dependency.
    failures=[]
    for name,args in [('custom_hybrid',('pbe0',.4,'d3bj')),('d2_HF',('hf',.25,'d2')),('D2_wrong_scale',('pbe',.25,'d2',.5)),('implicit_disp',('pbe',.25,'none',.75))]:
        try:specification(*args)
        except (ValueError,RuntimeError):failures.append(name)
    records['invalid_protocols_rejected']=failures
    try:
        for kind in ('d3zero','d3bj'):
            spec3=specification('pbe',dispersion=kind);ed,gd=evaluate(e,x,spec3);records[kind]=dict(status='evaluated',E=ed,gradient_norm=float(np.linalg.norm(gd)))
    except Exception as exc:records['d3_status']=dict(status='unavailable_or_error',error=str(exc))
    save()
    with tempfile.TemporaryDirectory() as tmp,threadpool_limits(limits=2):
        res=JobResources(768,Path(tmp),64);kw=dict(name='sto-3g',method='pbe',grid=(30,12,24),chol_tol=1e-10,res=res)
        for label,els,xx in [('water',e[:3],w),('water_dimer',e,x)]:
            print('START',label,flush=True)
            try:
                t=time.perf_counter();a,ga=base_gradient(els,xx,**kw);base_s=time.perf_counter()-t
                t=time.perf_counter();b,gb=gradient(els,xx,dispersion='d2',**kw);disp_s=time.perf_counter()-t
                d,g=evaluate(els,xx,spec);v=np.random.default_rng(9).normal(size=xx.shape);v-=v.mean(0);v/=np.linalg.norm(v);h=1e-3
                energies=[scf(els,xx+s*h*v,dispersion='d2',**kw)['E'] for s in (-1,1)];fd=(energies[1]-energies[0])/(2*h)
                r=dict(E_base=a['E'],E_corrected=b['E'],dispersion_Eh=d,energy_addition_error=abs(b['E']-a['E']-d),gradient_addition_error=float(np.max(abs(gb-ga-g))),fd_error=abs(fd-np.sum(gb*v)),closure=b['energy_ledger']['closure_error'],base_Eg_s=base_s,corrected_Eg_s=disp_s,geometry_bohr=xx.tolist(),elements=els,gradient=gb.tolist())
                r['passed']=r['energy_addition_error']<1e-10 and r['gradient_addition_error']<1e-8 and r['fd_error']<3e-6 and abs(r['closure'])<1e-10;records[label]=r
            except Exception as exc:records[label]=dict(passed=False,error=str(exc),trace=traceback.format_exc())
            save();print('RESULT',label,records[label],flush=True)
    # Real CLI with report/checkpoint and existing R22 minimum/TS machinery. D2 water ENGRAD, HF NH3 OPTTS.
    if os.getenv('ADTS_CLI_DIR'):
        import run_r24
        p=Path(os.environ['ADTS_CLI_DIR']);p.mkdir(parents=True,exist_ok=True)
        for label,txt in [('water_d2','! PBE STO-3G ENGRAD\n%method\n dispersion d2\nend\n%pal\n nprocs 2\nend\n%maxcore 400\n* xyz 0 1\nO 0 0 0\nH 0.75672341159 0 0.58209493199\nH -0.75672341159 0 0.58209493199\n*\n'),('nh3_ts','! HF STO-3G OPTTS\n%pal\n nprocs 2\nend\n%maxcore 400\n%resources\n budget 200\n block 64\nend\n%geom\n geom_maxiter 25\n gtol 1e-5\nend\n* xyz 0 1\nN 0 0 0.01\nH 1.005 0 0\nH -0.5025 0.870355 0\nH -0.5025 -0.870355 0\n*\n')]:
            f=p/(label+'.inp');f.write_text(txt);sys.argv=['adts-r24',str(f)];t=time.perf_counter();print('CLI_START',label,flush=True)
            try:
                code=run_r24.main();s=json.loads((p/(label+'.summary.json')).read_text());records['cli_'+label]=dict(exit_code=code,status=s['status'],E=s.get('E'),seconds=time.perf_counter()-t,new_evaluations=s.get('new_evaluations'),classification=s.get('classification'),error=s.get('error'))
            except Exception as exc:records['cli_'+label]=dict(error=str(exc),trace=traceback.format_exc())
            save();print('CLI_RESULT',label,records['cli_'+label].get('status'),flush=True)
if __name__=='__main__':main()
