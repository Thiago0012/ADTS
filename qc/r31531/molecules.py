"""Independent isolated native arms. Within-lane common JIT warm-up, no shared E/g."""
from base import *
from run import main
from input_r27 import A
from contextlib import redirect_stdout,redirect_stderr
import resource,traceback,subprocess
def prepare():
    rng=np.random.default_rng(3153108)
    for i,name in enumerate(('cis','trans','NH3','HCN')):
        water=i<2
        if water:
            c=read(root/f'qc/r315/results/SC02_{name}_590.json')['certificate']
            case='G3_sc02_'+name
        else:
            c=read(root/f'qc/r3153/reference_data/{name}.json')['certificate']
            case='G2_'+name
        m=read(root/f'qc/r3153/inputs/{case}/spec.json')
        text=(root/f'qc/r3153/inputs/{case}/job.inp').read_text()
        V=np.asarray(c['cartesian_modes']);x=np.asarray(c['geometry_bohr'])
        n=V.shape[1];a=rng.normal(size=n);a[0]=(-1.)**i*norm(a[1:])
        shift=.085*a/norm(a)
        y=x+(V@shift).reshape(x.shape)
        text=text.split('* xyz')[0].replace('budget '+str(m['budget']),'budget 100')+'* xyz 0 1\n'
        text+=''.join(t['element']+' '+' '.join('%.17g'%b for b in row)+'\n' for t,row in zip(m['atoms'],y*A))+'*\n'
        q=here/'inputs'/name;q.mkdir(parents=True,exist_ok=True)
        (q/'job.inp').write_text(text)
        for arm,v in [('MR','refined'),('ADV','combined')]:
            save_json(q/(arm+'.json'),dict(m,variant=v,budget=100))
        save_json(q/'ref.json',dict(shift=shift,**{k:c[k] for k in ['geometry_bohr','masses_u','unstable_mode','frequencies_cm1','E']}))
def job(name,arm):
    q=here/'inputs'/name;d=raw/(name+'_'+arm)
    if (d/'metrics.json').exists():return
    if d.exists():raise RuntimeError('inspect interrupted job before continuing')
    flags=['--optimizer',arm] if arm in ('Q02','AB') else ['--advanced',str(q/(arm+'.json'))]
    old=raw/'interruption'/d.name
    if old.exists():flags+=['--resume-from',str(old)]
    sys.argv=['adts-r315',str(q/'job.inp'),'--out',str(d),*flags]
    t=time.perf_counter();cpu=time.process_time()
    with (raw/(d.name+'.log')).open('w') as f,redirect_stdout(f),redirect_stderr(f):
        try:rc=main(r315=True)
        except (Exception,SystemExit):
            traceback.print_exc()
            rc=99
    r=read(d/'result.json') if (d/'result.json').exists() else {}
    a=r.get('accounting',{})
    info=dict(case=name,arm=arm,code=rc,seconds=time.perf_counter()-t,cpu=time.process_time()-cpu,
          peak_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,status=r.get('status'),
          calls=a.get('native_new_evaluations'),attempts=a.get('attempted_new_Eg'),pid=r.get('protocol'))
    if old.exists():
        info['imported']=len(read(d/'reused.json')['keys'])
        info['fresh_after_restart']=info['calls']
        info['calls']+=info['imported']
    save_json(d/'metrics.json',info)
    print(name,arm,rc,info['status'],info['calls'],round(info['seconds'],2),flush=True)
    if rc==99:raise RuntimeError((raw/(d.name+'.log')).read_text()[-420:])
if __name__=='__main__':
    if sys.argv[1]=='prepare':prepare()
    else:
        for item in sys.argv[1:]:
            name,arm=item.split(':');job(name,arm)
