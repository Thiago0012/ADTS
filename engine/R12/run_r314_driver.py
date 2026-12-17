#!/usr/bin/env python3
"""ADTS v0.39: native scientific report, structured events and mechanism exports."""
import os
# Set before Numba import: historical bootstrap defaults to four threads.
os.environ.setdefault("NUMBA_NUM_THREADS",str(len(os.sched_getaffinity(0)) if hasattr(os,"sched_getaffinity") else (os.cpu_count() or 1)))
import bootstrap_r12
import argparse,hashlib,json,os,platform,shutil,signal,sys,time,traceback,tempfile,resource,fcntl
from pathlib import Path
import numpy as np
from threadpoolctl import threadpool_limits,threadpool_info
from numba import set_num_threads
from input_r27 import read_xyz,write_xyz
from contract_r30 import parse,saddle_status,resource_plan,frequency_status,minimum_status,output_folder,archive_exports
from resources_r12 import JobResources
from grid_r18 import cache_plan,count
from resources_r7 import available
from basis_r7 import basis,Z
from adts_el import MASS
from search_r9 import dump,ident,chart,same
from oracle_r30 import Oracle
from gradient_r20 import gradient_tile
from eri_kernel_r19 import record_bytes
from report_r27 import Report as CandidateReport, diagnostic

class Report(CandidateReport):
    """Same report and scientific data; correct version in human and event streams."""
    def line(self,s):
        return super().line(s.replace("Version 0.39 | R27-CANDIDATE | Development build", "Version 0.27-rc1 | R30-QUAL | Experimental release candidate"))
    def event(self,stage,**kw):
        if stage=="ADTS_VERSION":kw["version"]="0.27-rc1"
        return super().event(stage,**kw)

from native_dispatch_r314 import TASKS as R314_TASKS, dispatch as r314_dispatch, fingerprint as r314_fingerprint
from vibrations_r22 import classify
from molecular_math_r22 import molecular
from branch_r22 import trace as descend,connectivity_audit

def plan(d,res):
    b=basis(tuple(d['elements']),d['basis']);n=len(b[0]);i,j=np.tril_indices(n);N=len(i);m=int(np.sum(b[-1][i]*b[-1][j]));nt=int(np.max(np.prod(b[1][i]+b[1][j]+1,axis=1)));B=res.block;M=len(d['elements'])*d['surface_n'] if d['dielectric'] is not None else 0;A=len(d['elements']);rb=record_bytes(b,np.column_stack([i,j])) if np.max(b[1].sum(1))<=2 else m*(40+32*nt);buf=rb+8*n*n*40+N*8*12;tile=gradient_tile(B,d['threads']);work=rb+8*(8*tile*N+60*n*n+N*A*3+128*tile*(3*A+8)+N*10)
    while work>res.limit and tile>min(16,B):
        tile=max(min(16,B),tile//2);work=rb+8*(8*tile*N+60*n*n+N*A*3+128*tile*(3*A+8)+N*10)
    return dict(eri_control=dict(adjoint=d['adjoint_mode'],derivative_budget=d['derivative_budget'],pivot_policy='fixed' if d['fixed_pivots'] is not None else 'adaptive',fixed_rank=len(d['fixed_pivots']) if d['fixed_pivots'] is not None else None),scf_mode=d["scf_mode"],xc_cache=cache_plan(n,A,d["grid"],res.limit,d["grid_cache"]) if d["method"]!="hf" else None,atoms=A,electrons=sum(Z[e] for e in d['elements'])-d['charge'],orbitals=n,pairs=N,primitive_pairs=m,surface_points=M,grid_points=A*count(d['grid']) if d['method']!='hf' else 0,requested_memory_bytes=res.requested,effective_memory_bytes=res.limit,eri_work_bytes=buf+3*min(32,N)*N*8,gradient_work_upper_bound_bytes=work,gradient_tile=tile,solvation=d.get('solvation'),solvent_gradient_work_bytes=8*(m*70+min(B,M)*A*3+A*12) if M else 0,nonpolar_work_bytes=8*(A*d["nonpolar"]["points"]*12+A*A*3+B*A*24) if d.get("nonpolar") else 0,solvent_potential_bytes=8*M*N,solvent_work_bytes=8*(12*d['surface_n']**2+B*M*12+M*A*6+M*20) if M else 0,xc_work_bytes=8*(B*(8*A*A+60*n+20*A)+60*n*n) if d['method']!='hf' else 0,ao_potential_work_bytes=8*(B*n*n+B*N+M*A*3+n*n*30) if M else 0,rank_unknown=True,disk_factor_plus_adjoint_worst_case_bytes=16*N*N,free_disk_bytes=shutil.disk_usage(res.scratch).free)

OUTPUT_SUFFIXES = ('.out','.json','.grad','.hess','.freq','.modes.json','.final.xyz','.last_scf.xyz','.last_gradient.xyz','.last.grad','.last_pivots.json','.trj.xyz','.opt','.opt.trj.xyz','.network.json','.edges.tsv','.paths.csv','.energies.csv',*(f'.branch{i}.trj.xyz' for i in range(1,5)))
def check_outputs(folder,stem,files,resume):
    paths=[folder/(stem+s) for s in OUTPUT_SUFFIXES]
    paths.extend(folder/(stem+s) for s in ('_caminhos','.results','.logs','.summary.json'))
    for p in paths:
        if str(p.resolve()) in files or any(p==Path(f) or p in Path(f).parents for f in files):
            raise ValueError('Input file collides with result path: '+str(p))
        if p.is_symlink():raise ValueError('Symlink result path rejected: '+str(p))
        if not resume and p.exists():raise FileExistsError('Existing result; choose a new input stem or --resume: '+str(p))
        if resume and p.exists():
            for q in ([p]+list(p.rglob('*')) if p.is_dir() else [p]):
                if q.is_symlink() or (q.is_file() and q.stat().st_nlink>1):raise ValueError('Linked result rejected: '+str(q))
    for p in (folder/'.adts_work',folder/'.adts_work'/stem):
        if p.is_symlink():raise ValueError('Symlink work directory rejected: '+str(p))
    root=folder/'.adts_work'/stem
    if any(root in Path(f).parents for f in files):raise ValueError('Input inside reserved work directory')
    if root.exists():
        for q in root.rglob('*'):
            if q.is_symlink() or (q.is_file() and q.stat().st_nlink>1):raise ValueError('Linked work file rejected: '+str(q))

def main(oracle_class=Oracle,report_class=Report,version="0.27-rc1",version_label="R30 qualification; internal 0.41"):
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--version',action='version',version=f'ADTS {version} ({version_label})');p.add_argument('input');p.add_argument('--report-level',choices=('NORMAL','VERBOSE','DEBUG'),default='NORMAL');p.add_argument('--resume',action='store_true');p.add_argument('--plan',action='store_true');p.add_argument('--output-dir');p.add_argument('--flat',action='store_true');a=p.parse_args();f=Path(a.input).resolve();d=parse(f);stem=f.stem
    if hasattr(oracle_class, 'resolve_profile'):oracle_class.resolve_profile(d)
    if a.flat and a.output_dir:raise ValueError('Choose --flat OR --output-dir')
    folder=output_folder(f,a.flat,a.output_dir)
    if f.suffix.lower()!='.inp':raise ValueError('Expected a native .inp file')
    if d['backend']!='packed' or d['method'] not in ('hf','pbe','pbe0','lc-lda-pbec'):raise ValueError('R12 packed HF/PBE/PBE0/LC reference only')
    from energy_r27 import specification
    specification(d['method'],d['ax'],d['dispersion'],d['dispersion_s6'],d['dispersion_atm'],d['omega'])
    if d['method']=='lc-lda-pbec':
        b=basis(tuple(d['elements']),d['basis']);n=len(b[0])
        if n>40 or np.max(b[1].sum(1))>2 or d['dielectric'] is not None or d['mult']!=1 or d['unrestricted']:raise ValueError('R27 LC: gas-phase restricted singlets, <=40 s/p/d Cartesian AOs')
        if d['fixed_pivots'] is not None:raise ValueError('R27 LC fixed-pivot cross-geometry anchoring is not yet supported')
    x=np.array(d['geometry']);els=d['elements'];m=np.array(d['masses'] if d['masses'] is not None else [MASS[e] for e in els]);st=[];mem=[];opts=d['search'];root=folder/'.adts_work'/stem
    for fn in opts.get('structure_paths',[]):st.append((Path(fn).stem,read_xyz(fn)[1]))
    for fn in opts.get('memory_paths',[]):mem.append((Path(fn).stem,read_xyz(fn)[1]))
    if a.plan or d['task']=='plan':
        scratch=Path(os.environ.get('ADTS_SCRATCH',str(f.parent))).resolve()
        if not scratch.is_dir():raise ValueError('ADTS_SCRATCH must exist')
        pl=resource_plan(plan(d,JobResources(d['memory_mib'],scratch,d['block'])),d)
        print(json.dumps(pl,indent=2));return 0 if pl['plan_passed'] else 2
    if any(folder==Path(q) for q in d['files']):raise ValueError('Output directory collides with input')
    folder.mkdir(parents=True,exist_ok=True)
    check_outputs(folder,stem,d['files'],a.resume)
    root.mkdir(parents=True,exist_ok=True);lock=root/'RUN.lock';fd=os.open(lock,os.O_CREAT|os.O_RDWR,0o600)
    try:fcntl.flock(fd,fcntl.LOCK_EX|fcntl.LOCK_NB)
    except BlockingIOError:os.close(fd);print('Calculation directory is locked by an active process',file=sys.stderr);return 2
    os.ftruncate(fd,0);os.write(fd,f'{os.getpid()} {platform.node()}\n'.encode());r=None;rep=None;o=None;session=None;t=time.monotonic();out=dict(version=version,internal_version='0.41',standard_profile=d['standard_profile'],task=d['task'],status='incomplete',warning='Nuclear evidence on approximate PES only; no claim of global coverage, electronic stability or solvent convergence.')
    try:
        check_outputs(folder,stem,d['files'],a.resume)
        if d['threads']>(len(os.sched_getaffinity(0)) if hasattr(os,'sched_getaffinity') else (os.cpu_count() or 1)):raise ValueError('Requested threads exceed CPU affinity')
        if a.resume and not (root/'job.json').exists():raise ValueError('No job to resume')
        if not a.resume and ((folder/(stem+'.out')).exists() or (root/'job.json').exists()):raise FileExistsError('Existing calculation; use --resume or a new input stem')
        # Job identity includes original input, dependent files and algorithm versions.
        scratch_base=Path(os.environ.get('ADTS_SCRATCH',str(root))).resolve();
        if not scratch_base.is_dir():raise ValueError('ADTS_SCRATCH must be an existing writable directory')
        session=Path(tempfile.mkdtemp(prefix='adts_'+stem+'_',dir=scratch_base));res=JobResources(d['memory_mib'],session,d['block']);kw={k:d[k] for k in ('charge','mult','method','ax','omega','unrestricted','dielectric','surface_n','surface_scheme','surface_width','surface_gamma','nonpolar','radii','chol_tol','solver','maxiter','scf_mode','grid_cache','stability_check','adjoint_mode','derivative_budget','fixed_pivots','dispersion','dispersion_s6','dispersion_atm')};kw.update(name=d['basis'],grid=tuple(d['grid']),res=res)
        if getattr(oracle_class,'uses_initial_geometry',False):kw['initial_geometry']=x.copy()
        o=oracle_class(els,kw,root,d['budget'],None);settings=dict(protocol=o.pid,input=d,masses=m.tolist(),r314_fingerprint=r314_fingerprint());job=ident(settings);out.update(protocol=o.pid,elements=els,charge=d['charge'],multiplicity=d['mult'],masses_amu=m.tolist(),energy_model=specification(d['method'],d['ax'],d['dispersion'],d['dispersion_s6'],d['dispersion_atm'],d['omega']),grid=d['grid'])
        if getattr(o,'frame',None) is not None:out['molecular_frame']=o.frame.metadata()
        if a.resume and json.loads((root/'job.json').read_text())['job']!=job:raise ValueError('Resume identity mismatch: input, files, code or dependencies changed')
        rep=report_class(folder,stem,els,a.resume,a.report_level);o.report=rep;res.reporter=rep.event
        if a.resume:
            archive_exports(folder,stem,OUTPUT_SUFFIXES,rep.session);rep.event('PREVIOUS_EXPORTS_ARCHIVED',session=rep.session)
        rep.event('OUTPUT_LAYOUT',path=str(folder),layout='one directory per job by default')
        if a.resume:
            for stale in list(root.glob('scratch_*'))+list(root.glob('adts_'+stem+'_*')):
                if stale!=session and stale.is_dir() and not stale.is_symlink():shutil.rmtree(stale);rep.event('ABANDONED_SCRATCH_REMOVED',folder=stale.name)
        if a.resume and (root/'search.json').exists():
            archive=root/'previous_search';archive.mkdir(exist_ok=True);shutil.copyfile(root/'search.json',archive/f'{time.time_ns()}.json');rep.event('RESUME_NOTE',action='replay optimizer using complete E/g cache; previous network snapshot preserved')
        dump(root/'job.json',dict(job=job,settings=settings));src=root/'source';src.mkdir(exist_ok=True)
        for i,(fn,h) in enumerate(d['files'].items()):
            dest=src/f'{i:03}_{Path(fn).name}';shutil.copyfile(fn,dest)
            if hashlib.sha256(dest.read_bytes()).hexdigest()!=h:raise RuntimeError('Source changed during copy')
        rep.event('JOB_START',task=d['task'].upper(),method=d['method'],basis=d['basis'],charge=d['charge'],multiplicity=d['mult'],threads=d['threads'],host=platform.node(),python=platform.python_version())
        rep.line('INPUT FILE\n'+f.read_text()+'\nEND INPUT FILE');rep.line('CARTESIAN COORDINATES (angstrom)');rep.line(''.join(f'{e:2s} '+' '.join(f'{q*.529177210903:.10f}' for q in v)+'\n' for e,v in zip(els,x)).rstrip())
        rep.effective(d,st);rep.event('MOLECULAR_MATH_PROFILE',trust_radius=d['trust_radius'],mode_directions=d['mode_directions'],surrogate=d['surrogate'],branch_integrator=d['branch_integrator'],path_agreement_tol=d['path_agreement_tol'],scope='R31.4 Q01 integrated experimental nuclear workflow; see r314/policy.json');pl=resource_plan(plan(d,res),d);rep.event('RESOURCE_PLAN',**pl);out['plan']=pl
        if not pl['plan_passed']:raise MemoryError('Resource plan failed: '+', '.join(pl['plan_failures']))
        for k in ('eri_work_bytes','gradient_work_upper_bound_bytes','solvent_work_bytes','solvent_gradient_work_bytes','nonpolar_work_bytes','xc_work_bytes','ao_potential_work_bytes'):
            if k in ('gradient_work_upper_bound_bytes','solvent_gradient_work_bytes') and d['task']=='sp':continue
            res.check(pl[k],k)
        # Exact disk rank unknown. Report worst case, check growth and actual adjoint size later.
        res.disk(pl['solvent_potential_bytes']);rep.event('DISK_NOTE',rank='unknown until Cholesky',worst_case_factor_adjoint_bytes=pl['disk_factor_plus_adjoint_worst_case_bytes']);set_num_threads(d['threads'])
        with threadpool_limits(limits=d['threads']):
            rep.event('THREAD_POOLS',pools=[dict(api=t['internal_api'],threads=t['num_threads']) for t in threadpool_info()]);task=d['task']
            if task in R314_TASKS:
                out.update(r314_dispatch(o,d,x,m,els,st,mem,rep))
            elif task=='sp':
                r=o.energy(x);out.update(E=r['E'],electronic=r,status='energy_converged')
            elif task=='engrad':
                E,g=o.eg(x);out.update(E=E,gradient=g.tolist(),status='gradient_computed');rep.gradient(o.key(x),E,g,x) if o.reused else None
            elif task=='opt':
                x,r,mode=molecular(o,x,m,'minimum',d['gtol'],d['geom_maxiter'],d['trust_radius'],d['hess_step'],d['ctol'],d['surrogate'],d['mode_directions']);c=r['classification'];out.update(optimization=r,status=minimum_status(c,d['gtol'],r['success']),E=c['E']);rep.classification(folder/stem,x,c,write_geometry=False)
            elif task in ('freq','optts','connect','optts-connect'):
                if task in ('optts','optts-connect'):
                    x,rr,mode=molecular(o,x,m,'index1',d['gtol'],d['geom_maxiter'],d['trust_radius'],d['hess_step'],d['ctol'],d['surrogate'],d['mode_directions']);c=rr['classification'];out['refinement']=rr
                else:c,mode=classify(o,x,m,d['gtol'],d['hess_step'],d['ctol'],force=task=='freq')
                rep.classification(folder/stem,x,c,write_geometry=False);out.update(classification=c,E=c['E'],status=c['kind']+'_nuclear' if c['stationary'] else 'inconclusive')
                if task in ('optts','optts-connect'):out['status']=saddle_status(c,d['gtol'],rr['success'])
                if task=='freq':out['status']=frequency_status(c,d['gtol'])
                if task in ('connect','optts-connect') and saddle_status(c,d['gtol'],task=='connect' or rr['success'])=='index1_nuclear':
                    br=[]
                    for step,tol in ((.18,.12),(.04,.06)):
                        for sign in (-1,1):
                            t0=descend(o,x,c,mode,m,sign,step,d['gtol'],maxiter=d['branch_maxiter'],local_tol=tol,integrator=d['branch_integrator']);br.append(t0);rep.branch_detail(len(br),t0,dict(c,geometry_bohr=x.tolist()),m)
                            from input_r13 import xyz_text
                            (folder/(stem+f'.branch{len(br)}.trj.xyz')).write_text(''.join(xyz_text(els,p['x'],f"E_Eh={p['E']}; {t0['status']}") for p in t0['path']))
                    audit=connectivity_audit(br,x,m,d['path_agreement_tol']);out['branches']=br;out['connectivity_audit']=audit;out['status']='nuclear_connectivity' if audit['accepted'] else 'connectivity_inconclusive';dump(rep.results/'connectivity'/'agreement.json',audit);rep.event('CONNECTIVITY_AUDIT',**audit)
                elif task in ('connect','optts-connect'):out['status']='connectivity_inconclusive'
            if task!='adtssearch' and task not in R314_TASKS:
                out['geometry_bohr']=x.tolist();write_xyz(folder/(stem+'.final.xyz'),els,x,out['status']+'; final geometry of requested operation')
                rep.line('FINAL CARTESIAN COORDINATES (angstrom)');rep.line(''.join(f'{e:2s} '+' '.join(f'{q*.529177210903:.10f}' for q in v)+'\n' for e,v in zip(els,x)).rstrip())
                if task!='sp':
                    E,g=o.eg(x);np.savetxt(folder/(stem+'.grad'),g,header=f'ADTS Cartesian gradient at .final.xyz, Eh/bohr; E_Eh {E:.14f}')
                # Only preserve partial/last files when distinct from the final geometry.
                if out['status'] in ('energy_converged','gradient_computed','minimum_nuclear','index1_nuclear','nuclear_connectivity'):
                    for suf in ('.last_scf.xyz','.last_gradient.xyz','.last.grad'):(folder/(stem+suf)).unlink(missing_ok=True)
    except (Exception,KeyboardInterrupt) as e:
        out.update(status='interrupted' if isinstance(e,KeyboardInterrupt) else 'incomplete',error=repr(e));
        if rep:rep.event('ERROR',message=repr(e));(rep.logs/'error.traceback.txt').write_text(traceback.format_exc());rep.line('Technical traceback: '+rep.logs.name+'/error.traceback.txt')
        else:print(repr(e),file=sys.stderr)
    finally:
        if rep:
            out['seconds']=time.monotonic()-t;out['peak_RSS_MiB']=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024;out['new_evaluations']=o.calls;out['reused']=o.reused;out['scf_checkpoints']=len(list(o.cache.glob('*.scf.json')));out['gradient_checkpoints']=len([q for q in o.cache.glob('*.json') if not q.name.endswith('.scf.json')]);dump(folder/(stem+'.json'),out)
            if out['status']=='incomplete' and (root/'search.json').exists():
                partial=json.loads((root/'search.json').read_text());out['partial_nodes']=len(partial['nodes']);out['partial_edges']=len(partial['edges']);dump(folder/(stem+'.json'),out)
            success=out['status'] in ('energy_converged','gradient_computed','minimum_nuclear','index1_nuclear','nuclear_connectivity','nuclear_network','frequencies_computed_nonstationary','higher_index_nuclear')
            if 'E' in out:rep.line(f"FINAL REPORTED ENERGY  {out['E']:.14f} Eh")
            out['exit_code']=0 if success else 2;dump(folder/(stem+'.summary.json'),out);rep.finalize(out);rep.event('FINAL_STATUS',status=out['status'],SCF_records=out['scf_checkpoints'],gradient_records=out['gradient_checkpoints'],seconds=out['seconds'],peak_RSS_MiB=out['peak_RSS_MiB']);rep.line('ADTS TERMINATED NORMALLY' if success else 'ADTS ENDED WITHOUT REQUESTED CONVERGENCE');rep.close()
        if session is not None:shutil.rmtree(session,ignore_errors=True)
        os.close(fd) # flock released even on process death; persistent lock inode prevents races
    print(out['status'],out.get('error',''),flush=True);return 0 if rep and success else 2
if __name__=='__main__':
    def stop(sig,frame):raise KeyboardInterrupt(f'signal {sig}')
    signal.signal(signal.SIGTERM,stop)
    try:sys.exit(main())
    except (ValueError,OSError,KeyError,RuntimeError,MemoryError,IndexError,TypeError) as e:
        print('ADTS INPUT/EXECUTION ERROR ['+diagnostic(str(e))[0]+']: '+str(e)+'\n'+diagnostic(str(e))[1],file=sys.stderr);sys.exit(2)
