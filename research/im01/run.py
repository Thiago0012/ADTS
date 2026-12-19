"""ADTS IM01. Use a fresh output directory for each command."""
from pathlib import Path
import argparse,json,sys,time,resource,traceback
root=Path(__file__).resolve().parents[2]
sys.path[:0]=[str(root/'engine/R12'),str(root/'research/q021')]
import run_r314 as native
from integrated_r314 import Session,Policy,save_json
from workflow import workflow,restore,multi
from syntax import translate
from input_r27 import read_xyz,write_xyz
import numpy as np
KEYS='charge mult method ax omega unrestricted dielectric surface_n surface_scheme surface_width surface_gamma nonpolar radii chol_tol solver maxiter scf_mode grid_cache stability_check adjoint_mode derivative_budget fixed_pivots dispersion dispersion_s6 dispersion_atm'.split()

class ResumeMixin:
    """Import only exact, complete native E/g records. No foreign certificates."""
    def sources(self,folders,replay):
        self.folders=folders;self.replay=replay;self.imported={}
        for p in folders:
            if json.loads((p/'policy.json').read_text())['pid']!=self.pid:
                raise ValueError('checkpoint protocol mismatch')
        if replay and not folders:raise ValueError('replay requires --resume-from')
    def eg(self,x):
        k=self.key(x);path=self.cache/(k+'.json')
        if not path.exists():
            for i,p in enumerate(self.folders):
                src=p/'checkpoint'/path.name
                if not src.exists():continue
                if src.is_symlink() or not src.is_file():raise ValueError('invalid record')
                a=self._record(src,k,x)
                if not 0<=a['electronic']['residual']<self.cfg.get('scf_residual_tol',1.e-8):
                    raise ValueError('residual exceeds profile')
                import shutil
                tmp=path.with_suffix('.part')
                shutil.copyfile(src,tmp)
                self._record(tmp,k,x)
                tmp.replace(path);self.imported[k]=i
                break
            else:
                if self.replay:raise RuntimeError('no exact checkpoint for '+k)
        return super().eg(x)

class ResumeOracle(ResumeMixin,native.Oracle):
    pass

def export(folder,els,r):
    from input_r27 import xyz_text
    c=r.get('certificate') or {}
    if 'geometry_bohr' in c:
        write_xyz(folder/'stationary_check.xyz',els,np.array(c['geometry_bohr']),c['kind'])
    if 'frequencies_cm1' in c:
        np.savetxt(folder/'freq_cm-1.txt',c['frequencies_cm1'],fmt='%.16g')
    if 'projected_hessian' in c:
        np.savetxt(folder/'H_mw.txt',c['projected_hessian'],header='Eh/(bohr^2 u) in chart_Q of result.json')
    for branch in r.get('irc',{}).get('branches',[]):
        lines=[]
        for pt in branch['path']:
            lines.append(xyz_text(els,np.array(pt['cartesian_bohr']),f"{pt['arc']:.16g} bohr sqrt(u) {pt['E']:.17g} Eh"))
        (folder/f"irc_{branch['sign']:+}_{branch['level']}.xyz").write_text(''.join(lines))

def main(r315=False):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input',type=Path)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--task',choices=('optts','full','freq','connect'))
    parser.add_argument('--optimizer',choices=('Q02','AB'),default=None)
    parser.add_argument('--integrator',choices=('bdf2','trap_exp'),default='bdf2')
    parser.add_argument('--from-ts',type=Path)
    parser.add_argument('--resume-from',type=Path,action='append',default=[])
    parser.add_argument('--replay-only',action='store_true')
    parser.add_argument('--plan',action='store_true')
    if r315:
        parser.add_argument('--advanced',type=Path,help='ADTS-Advanced/1 experimental search manifest')
        parser.add_argument('--sc02',action='store_true',help='experimental Water SC02-G, dense HF/STO-3G TightSCF only')
        parser.add_argument('--overlap-driver',choices=('evd','ev','evr'),default='evd')
    args=parser.parse_args()
    sc02=r315 and args.sc02
    text,task,ctrl,extra=translate(args.input,args.task,r315=r315)
    sc02=sc02 or ctrl.get('solvent')=='SC02-G'
    if args.from_ts and task not in ('connect','freq'):parser.error('restart requires connect or freq')
    ab='calc_hess' in ctrl or 'recalc_hess' in ctrl
    if ab and args.optimizer=='Q02':parser.error('explicit model Hessian requires AB')
    args.optimizer=args.optimizer or ('AB' if ab else 'Q02')
    folder=args.out;folder.mkdir(parents=True,exist_ok=False)
    f=folder/'effective.inp';f.write_text(text)
    d=native.driver.parse(f)
    selected=ResumeOracle
    if sc02:
        from sc02_profile import AtlasOracle,profile,estimate
        profile(d,ctrl,args.overlap_driver)
        class ResumableAtlas(ResumeMixin,AtlasOracle):
            pass
        selected=ResumableAtlas
    else:native.Oracle.resolve_profile(d)
    if d['dielectric'] is not None:
        if not sc02 and d['solvation'].get('model')!='ADTS-SOLV-Water-SC01':
            parser.error('Water requires ADTS-SOLV(Water-GC2) with SC01')
        from frame_sc01 import CubicFrame
        save_json(folder/'water.json',dict(profile=d['solvation'],nodes=d['surface_n'],epsilon=d['dielectric']))
    if d['gtol']>1e-5 or d['ctol']!=1e-6 or d['hess_step']!=.003:parser.error('invalid Q01 tolerances')
    x=np.array(d['geometry']);els=d['elements'];m=np.array(d['masses'] or [native.driver.MASS[e] for e in els])
    spec=None
    if r315 and args.advanced:
        if extra or args.from_ts or ab or args.optimizer!='Q02' or args.integrator!='bdf2' or args.overlap_driver!='evd':
            parser.error('Advanced requires a single input, EVD and default controls')
        sys.path.insert(0,str(root/'research/r3153'))
        sys.path.insert(0,str(root/'research/r31531'))
        from portfolio import manifest,run as advanced_run
        spec=manifest(args.advanced,els,d,task)
        save_json(folder/'manifest.json',spec)
        args.optimizer='Advanced'
    seeds=[x]
    if extra and (args.from_ts or task not in ('optts','full')):parser.error('Seed requires OptTS')
    if len(extra)>=12:parser.error('at most 12 seeds')
    for i,file in enumerate(extra,1):
        sy,y=read_xyz(file)
        if list(sy)!=list(els):parser.error('different atom mapping in seed')
        if d['dielectric'] is not None and not sc02:CubicFrame.choose(els,y)
        seeds.append(y);(folder/f'seed_{i:02d}.xyz').write_bytes(Path(file).read_bytes())
    res=native.driver.JobResources(d['memory_mib'],folder,d['block'])
    plan=native.driver.resource_plan(native.driver.plan(d,res),d)
    if not plan['plan_passed']:raise MemoryError('resource plan refused')
    if sc02:
        plan['sc02']=estimate(d,res,seeds)
        d.update(surface_scheme='sc02',solver='dense')
    cfg={k:d[k] for k in KEYS}
    if r315:
        ctrl['overlap_driver']=cfg['overlap_driver']=args.overlap_driver
    if 'scf_residual_tol' in ctrl:
        cfg['scf_residual_tol']=ctrl['scf_residual_tol']
    cfg.update(name=d['basis'],grid=tuple(d['grid']),res=res,initial_geometry=x.copy())
    pol=Policy(radius=d['trust_radius'],gtol=d['gtol'],ctol=d['ctol'],h=d['hess_step'],
               maxiter=d['geom_maxiter'],min_pair_bohr=.35,refine_budget=min(260,d['budget']),
               irc_budget=d['budget'],irc_integrator='trap_exp',monitor_every=12,max_steps=ctrl.get("irc_steps",600))
    if 'scf_residual_tol' in ctrl:
        from inspect import signature
        from engine_r28 import scf
        if 'scf_residual_tol' not in signature(scf).parameters:parser.error('TightSCF requires the native IM01 build')
    if args.plan:
        save_json(folder/'plan.json',dict(plan=plan,task=task,policy=vars(pol),options=ctrl,optimizer=args.optimizer,seeds=len(seeds)))
        print(task,args.optimizer,len(seeds),'seed(s), plan passed')
        return 0
    rep=native.Report(folder,'run',els,False,'NORMAL');res.reporter=rep.event
    native.driver.set_num_threads(d['threads'])
    start=time.monotonic();r=dict(status='technical_failure',connected=False,local=False)
    try:
        oracle=selected(els,cfg,folder,d['budget'],rep)
        oracle.sources(args.resume_from,args.replay_only)
        s=Session(oracle,m,pol,d['budget'])
        (folder/'input.inp').write_bytes(args.input.read_bytes())
        save_json(folder/'policy.json',dict(policy=vars(pol),pid=s.pid,plan=plan,budget=d['budget'],
                                          task=task,options=ctrl,optimizer=args.optimizer,integrator=args.integrator))
        if args.from_ts:
            data=args.from_ts.read_bytes()
            x=restore(s,json.loads(data))
            (folder/'restart.json').write_bytes(data)
        with native.driver.threadpool_limits(limits=d['threads']):
            interval=ctrl.get('recalc_hess')
            if spec is not None:
                r=advanced_run(s,x,task,spec,folder)
            elif task=='engrad':
                e,g=s.eg(x)
                r.update(status='gradient',x=x,E=e,g=g,protocol=s.pid,accounting=s.accounting())
            elif extra:r=multi(s,seeds,task,args.optimizer,args.integrator,folder,interval)
            else:r=workflow(s,x,task,args.optimizer,args.integrator,folder/'ts.json',interval)
        if args.resume_from:
            save_json(folder/'reused.json',dict(sources=[str(p) for p in args.resume_from],keys=oracle.imported))
        export(folder,els,r)
        for i in range(len(seeds) if extra else 0):
            sub=folder/f'seed_{i:02d}'
            export(sub,els,json.loads((sub/'result.json').read_text()))
        if r315:print(r['status'],r['accounting']['native_new_evaluations'],'new E/g,',len(oracle.imported),'imported')
        else:print(r['status'],s.calls,'E/g')
        if 'network' in r:
            net=r['network']
            print(len(net['saddles']),'saddles,',len(net['edges']),'verified connections')
        return 0 if (r['status']=='gradient' or r['connected'] or (task=='optts' and r['local']) or
                    (task=='freq' and r['status'] in ('minimum','index1','higher_index'))) else 2
    except Exception:
        r['error']=traceback.format_exc()
        raise
    finally:
        r.update(seconds=time.monotonic()-start,peak_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        save_json(folder/'result.json',r);rep.close()
if __name__=='__main__':
    try:sys.exit(main())
    except (ValueError,OSError,MemoryError,RuntimeError) as e:sys.exit('ADTS IM01: '+str(e))
