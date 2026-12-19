"""Frozen budgets. One process per lane. Existing records are not overwritten."""
from common import *
from input_r27 import A
import contextlib,traceback,subprocess
from run import main
from freq_r314 import spectrum_ok
base=Path(os.environ.get('PRIOR','/dev/shm/r315/suite'))
inputs=here/'inputs'
def reference(case):
    fixture=here/'reference_data'/(case+'.json')
    if fixture.exists():return read(fixture)
    src={'trans':'peroxide/seed_00','cis':'peroxide/seed_01','NH3':'NH3','HCN':'HCN','water':'water','cisW':'cis'}
    return read(base/src[case]/'result.json')
def atoms(e):
    return [dict(id=str(i+1),element=a) for i,a in enumerate(e)]
def design(tag,e,x,cap,water=False,tight=True,q=0,extra=None,sc02=False,task='OptTS',n=590):
    case=inputs/tag
    case.mkdir(exist_ok=True)
    text='! HF STO-3G '+task+' AdaptiveSCF GridLebedev'+(' TightSCF' if tight else '')
    if sc02:text+=' ADTS-SOLV(Water-SC02)'
    elif water:text+=' ADTS-SOLV(Water-GC2)'
    text+=f"""
%pal
 nprocs 1
end
%maxcore 1800
%resources
 block 128
 budget {cap}
end
%scf
 chol_tol 1e-10
end
%geom
 trust_radius 0.2
 gtol 1e-5
 hess_step 0.003
 geom_maxiter 60
end
"""
    if sc02 or water:text+=f'%solvent\n surface_n {n}\nend\n'
    text+=f'* xyz {q} 1\n'+''.join(k+' '+' '.join(f'{v:.17g}' for v in row)+'\n' for k,row in zip(e,np.asarray(x)*A,strict=True))+'*\n'
    m=dict(schema='ADTS-Advanced/1',source='guess',charge=q,multiplicity=1,budget=cap,atoms=atoms(e))
    if extra:m.update(extra)
    if (case/'job.inp').exists():
        assert text==(case/'job.inp').read_text() and read(case/'spec.json')==jsonable(m)
    else:
        (case/'job.inp').write_text(text);save_json(case/'spec.json',m)
    return case
def job(tag,arm,extra=()):
    d=raw/(tag+'_'+arm);case=inputs/tag
    if (d/'timing.json').exists():return
    if d.exists():raise RuntimeError('interrupted job requires audit')
    saved=sys.argv[:]
    sys.argv=['adts-r315',str(case/'job.inp'),'--out',str(d),*extra]
    if arm.startswith('ADV'):sys.argv+=['--advanced',str(case/'spec.json')]
    start=time.perf_counter();rc=99
    with (raw/(d.name+'.log')).open('w') as f,contextlib.redirect_stdout(f),contextlib.redirect_stderr(f):
        try:rc=main(r315=True)
        except (Exception,SystemExit):traceback.print_exc()
    sys.argv=saved
    res=read(d/'result.json') if (d/'result.json').exists() else {}
    stats=dict(tag=tag,arm=arm,rc=rc,status=res.get('status','technical_failure'),seconds=time.perf_counter()-start,
               peak=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
               Egs=res.get('accounting',{}).get('native_new_evaluations'),cap=read(case/'spec.json')['budget'])
    save_json(d/'timing.json',stats)
    print(tag,arm,rc,stats['status'],stats['Egs'],round(stats['seconds'],2),flush=True)
    if rc==99:raise RuntimeError((raw/(d.name+'.log')).read_text()[-600:])
def pair(case,tag,amp=0,axis='mode',cap=56):
    r=reference(case);c=r['certificate']
    e={'NH3':['N','H','H','H'],'water':['N','H','H','H'],'HCN':['C','N','H']}.get(case,['O','O','H','H'])
    X=np.asarray(c['geometry_bohr']);V=np.asarray(c['cartesian_modes'])
    v={'mode':V[:,0],'stable':V[:,1],'mix':(V[:,0]+V[:,-1])/np.sqrt(2)}[axis]
    x=X+amp*v.reshape(X.shape)
    p=design(tag,e,x,cap,case in ('water','cisW'),case in ('cis','trans','cisW'))
    save_json(p/'source.json',dict(case=case,amp=amp,axis=axis,
        E=c['E'],x=X,m=c['masses_u'],mode=c['unstable_mode'],freq=c['frequencies_cm1'],protocol=c['protocol']))
    for arm in (['ADV','Q02'] if amp<0 or case in ('trans','water') else ['Q02','ADV']):job(tag,arm)
def event(name,text):
    lab=Path(os.environ['LAB'])
    p=lab/(name+'.event.msg');p.write_text(text)
    subprocess.run(['bash',lab/'send',str(p)],check=True)
if __name__=='__main__':
    for arg in sys.argv[1:]:
        if arg=='gas':
            for case in ('NH3','HCN','trans','cis'):pair(case,'G2_'+case)
        elif arg=='water':
            for case in ('water','cisW'):pair(case,'G2_'+case)
        elif arg=='perturb':
            for i,(case,d,v) in enumerate([('NH3',.04,'mode'),('NH3',-.04,'stable'),('NH3',.12,'mix'),
                 ('NH3',-.12,'mode'),('HCN',-.04,'mix'),('trans',.12,'stable'),('cis',-.12,'mix')]):
                pair(case,'G2p_'+str(i)+'_'+case,d,v,64)
        elif arg=='sc02':
            for case in ['trans','cis']:
                a=read(root/f'qc/r315/results/SC02_{case}_590.json')
                tag='G3_sc02_'+case
                design(tag,['O','O','H','H'],a['certificate']['geometry_bohr'],48,sc02=True)
                job(tag,'ADV')
        else:raise ValueError(arg)
        event(arg,'R31.5.3 · '+arg+' · '+', '.join(p.parent.name+' '+read(p)['status'] for p in sorted(raw.glob('G*/timing.json')) if p.stat().st_mtime>time.time()-300)[-1200:])
