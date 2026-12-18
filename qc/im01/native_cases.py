"""IM01. Native electronic evaluations only. Coordinates of seeds in angstrom."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'q021'))
from laboratory import *
from integrated_r314 import distance,aligned
def spec(geom,charge=0,basis='STO-3G',budget=1500,task='OPTTS-CONNECT',trust=.2,method='HF'):
    xyz=''.join(row[0]+' '+' '.join(format(float(v),'.17g') for v in row[1:])+'\n' for row in geom)
    return f"""! {method} {basis} {task} AdaptiveSCF GridLebedev
%pal
 nprocs 2
end
%maxcore 1500
%resources
 block 128
 budget {budget}
end
%scf
 chol_tol 1e-10
end
%geom
 trust_radius {trust}
 hess_step 0.003
 gtol 1e-5
 geom_maxiter 60
end
* xyz {charge} 1
{xyz}*
"""
def peroxide(degrees):
    a=np.deg2rad(degrees)
    return [('O',-.73,0,0),('O',.73,0,0),('H',-.91,.96,0),('H',.91,.96*np.cos(a),.96*np.sin(a))]
def chain(name,geom,cap=1100,task='optts-connect',trust=.2,**kw):
    inp=spec(geom,budget=cap,task=task.upper(),trust=trust,**kw)
    def act(d,s,x):
        d['start']=x
        r=execute(s,task,x);c=r.get('certificate')
        if c and spectrum_ok(c):s.verify(r['x'],c)
        d.update(result=r,status=r['status'],success=r['status']=='empirical_irc_agreement')
        if c:print('Q01',c.get('kind'),c.get('gradient_norm'),c.get('frequencies_cm1'),flush=True)
    return run(name,inp,Policy(radius=trust,maxiter=60,min_pair_bohr=.35,refine_budget=min(cap,260),irc_budget=cap,
            irc_integrator='trap_exp',monitor_every=12,max_steps=400),cap,act)
if __name__=='__main__':
    for name,angle in [('cis',6.),('trans',174.)]:
        if not (raw/f'torsion/{name}/data.json').exists():
            chain('torsion/'+name,peroxide(angle))
