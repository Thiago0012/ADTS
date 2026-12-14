#!/usr/bin/env python3
"""ADTS v0.32: native scientific report, structured events and mechanism exports."""
import os
# Set before Numba import: historical bootstrap defaults to four threads.
os.environ.setdefault("NUMBA_NUM_THREADS",str(len(os.sched_getaffinity(0)) if hasattr(os,"sched_getaffinity") else (os.cpu_count() or 1)))
import bootstrap_r12
import argparse,hashlib,json,os,platform,shutil,signal,sys,time,traceback,tempfile,resource,fcntl
from pathlib import Path
import numpy as np
from threadpoolctl import threadpool_limits,threadpool_info
from numba import set_num_threads
from input_r20 import parse,read_xyz,write_xyz
from resources_r12 import JobResources
from grid_r18 import cache_plan,count
from resources_r7 import available
from basis_r7 import basis,Z
from adts_el import MASS
from search_r9 import dump,ident,chart,same
from oracle_r20 import Oracle
from gradient_r20 import gradient_tile
from eri_kernel_r19 import record_bytes
from report_r20 import Report, diagnostic
from vibrations_r12 import classify
from molecular_r12 import network
from optimize_r12 import minimize_molecule
from pes_r12 import hessian,refine
from branch_r12 import descend

def plan(d,res):
    b=basis(tuple(d['elements']),d['basis']);n=len(b[0]);i,j=np.tril_indices(n);N=len(i);m=int(np.sum(b[-1][i]*b[-1][j]));nt=int(np.max(np.prod(b[1][i]+b[1][j]+1,axis=1)));B=res.block;M=len(d['elements'])*d['surface_n'] if d['dielectric'] is not None else 0;A=len(d['elements']);rb=record_bytes(b,np.column_stack([i,j])) if np.max(b[1].sum(1))<=2 else m*(40+32*nt);buf=rb+8*n*n*40+N*8*12;tile=gradient_tile(B,d['threads']);work=rb+8*(8*tile*N+60*n*n+N*A*3+128*tile*(3*A+8)+N*10)
    while work>res.limit and tile>min(16,B):
        tile=max(min(16,B),tile//2);work=rb+8*(8*tile*N+60*n*n+N*A*3+128*tile*(3*A+8)+N*10)
    return dict(eri_control=dict(adjoint=d['adjoint_mode'],derivative_budget=d['derivative_budget'],pivot_policy='fixed' if d['fixed_pivots'] is not None else 'adaptive',fixed_rank=len(d['fixed_pivots']) if d['fixed_pivots'] is not None else None),scf_mode=d["scf_mode"],xc_cache=cache_plan(n,A,d["grid"],res.limit,d["grid_cache"]) if d["method"]!="hf" else None,atoms=A,electrons=sum(Z[e] for e in d['elements'])-d['charge'],orbitals=n,pairs=N,primitive_pairs=m,surface_points=M,grid_points=A*count(d['grid']) if d['method']!='hf' else 0,requested_memory_bytes=res.requested,effective_memory_bytes=res.limit,eri_work_bytes=buf+3*min(32,N)*N*8,gradient_work_upper_bound_bytes=work,gradient_tile=tile,solvation=d.get('solvation'),solvent_gradient_work_bytes=8*(m*70+min(B,M)*A*3+A*12) if M else 0,nonpolar_work_bytes=8*(A*d["nonpolar"]["points"]*12+A*A*3+B*A*24) if d.get("nonpolar") else 0,solvent_potential_bytes=8*M*N,solvent_work_bytes=8*(12*d['surface_n']**2+B*M*12+M*A*6+M*20) if M else 0,xc_work_bytes=8*(B*(8*A*A+60*n+20*A)+60*n*n) if d['method']!='hf' else 0,ao_potential_work_bytes=8*(B*n*n+B*N+M*A*3+n*n*30) if M else 0,rank_unknown=True,disk_factor_plus_adjoint_worst_case_bytes=16*N*N,free_disk_bytes=shutil.disk_usage(res.scratch).free)

OUTPUT_SUFFIXES = ('.out','.json','.grad','.hess','.freq','.final.xyz','.last_scf.xyz','.last_gradient.xyz','.last.grad','.last_pivots.json','.trj.xyz','.opt','.opt.trj.xyz','.network.json','.edges.tsv','.paths.csv','.energies.csv',*(f'.branch{i}.trj.xyz' for i in range(1,5)))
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

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--version',action='version',version='ADTS 0.32 (R20-ERI)');p.add_argument('input');p.add_argument('--report-level',choices=('NORMAL','VERBOSE','DEBUG'),default='NORMAL');p.add_argument('--resume',action='store_true');p.add_argument('--plan',action='store_true');a=p.parse_args();f=Path(a.input).resolve();d=parse(f);folder=f.parent;stem=f.stem
    if f.suffix.lower()!='.inp':raise ValueError('Expected a native .inp file')
    if d['backend']!='packed' or d['method'] not in ('hf','pbe','pbe0') or d['dispersion_s6'] is not None:raise ValueError('R12 packed HF/PBE/PBE0 only; other methods remain in historical drivers')
    x=np.array(d['geometry']);els=d['elements'];m=np.array(d['masses'] if d['masses'] is not None else [MASS[e] for e in els]);st=[];mem=[];opts=d['search'];root=folder/'.adts_work'/stem
    for fn in opts.get('structure_paths',[]):st.append((Path(fn).stem,read_xyz(fn)[1]))
    for fn in opts.get('memory_paths',[]):mem.append((Path(fn).stem,read_xyz(fn)[1]))
    if a.plan or d['task']=='plan':
        print(json.dumps(plan(d,JobResources(d['memory_mib'],folder,d['block'])),indent=2))
        return 0
    check_outputs(folder,stem,d['files'],a.resume)
    root.mkdir(parents=True,exist_ok=True);lock=root/'RUN.lock';fd=os.open(lock,os.O_CREAT|os.O_RDWR,0o600)
    try:fcntl.flock(fd,fcntl.LOCK_EX|fcntl.LOCK_NB)
    except BlockingIOError:os.close(fd);print('Calculation directory is locked by an active process',file=sys.stderr);return 2
    os.ftruncate(fd,0);os.write(fd,f'{os.getpid()} {platform.node()}\n'.encode());r=None;rep=None;o=None;session=None;t=time.monotonic();out=dict(version='0.32',task=d['task'],status='incomplete',warning='Nuclear evidence on approximate PES only; no claim of global coverage, electronic stability or solvent convergence.')
    try:
        check_outputs(folder,stem,d['files'],a.resume)
        if d['threads']>(len(os.sched_getaffinity(0)) if hasattr(os,'sched_getaffinity') else (os.cpu_count() or 1)):raise ValueError('Requested threads exceed CPU affinity')
        if a.resume and not (root/'job.json').exists():raise ValueError('No job to resume')
        if not a.resume and ((folder/(stem+'.out')).exists() or (root/'job.json').exists()):raise FileExistsError('Existing calculation; use --resume or a new input stem')
        # Job identity includes original input, dependent files and algorithm versions.
        scratch_base=Path(os.environ.get('ADTS_SCRATCH',str(root))).resolve();
        if not scratch_base.is_dir():raise ValueError('ADTS_SCRATCH must be an existing writable directory')
        session=Path(tempfile.mkdtemp(prefix='adts_'+stem+'_',dir=scratch_base));res=JobResources(d['memory_mib'],session,d['block']);kw={k:d[k] for k in ('charge','mult','method','ax','omega','unrestricted','dielectric','surface_n','surface_scheme','surface_width','surface_gamma','nonpolar','radii','chol_tol','solver','maxiter','scf_mode','grid_cache','stability_check','adjoint_mode','derivative_budget','fixed_pivots')};kw.update(name=d['basis'],grid=tuple(d['grid']),res=res)
        o=Oracle(els,kw,root,d['budget'],None);settings=dict(protocol=o.pid,input=d,masses=m.tolist());job=ident(settings)
        if a.resume and json.loads((root/'job.json').read_text())['job']!=job:raise ValueError('Resume identity mismatch: input, files, code or dependencies changed')
        rep=Report(folder,stem,els,a.resume,a.report_level);o.report=rep;res.reporter=rep.event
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
        rep.effective(d,st);pl=plan(d,res);rep.event('RESOURCE_PLAN',**pl);out['plan']=pl
        for k in ('eri_work_bytes','gradient_work_upper_bound_bytes','solvent_work_bytes','solvent_gradient_work_bytes','nonpolar_work_bytes','xc_work_bytes','ao_potential_work_bytes'):
            if k in ('gradient_work_upper_bound_bytes','solvent_gradient_work_bytes') and d['task']=='sp':continue
            res.check(pl[k],k)
        # Exact disk rank unknown. Report worst case, check growth and actual adjoint size later.
        res.disk(pl['solvent_potential_bytes']);rep.event('DISK_NOTE',rank='unknown until Cholesky',worst_case_factor_adjoint_bytes=pl['disk_factor_plus_adjoint_worst_case_bytes']);set_num_threads(d['threads'])
        with threadpool_limits(limits=d['threads']):
            rep.event('THREAD_POOLS',pools=[dict(api=t['internal_api'],threads=t['num_threads']) for t in threadpool_info()]);task=d['task']
            if task=='adtssearch':
                r=network(o,st,m,root,d['gtol'],opts['mesh'],opts['candidates'],opts['relax'],mem,d['geom_maxiter'],True,opts.get('max_pairs'));out.update(status=r['status'],n_nodes=len(r['nodes']),n_edges=len(r['edges']),direct_requested_pairs=sum(p['status']=='requested_nuclear_connection' for p in r['pairs']));
                target=[v['node'] for v in r['endpoints']];requested=[]
                for i in range(len(target)):
                    for j in range(i+1,len(target)):
                        a,b=target[i],target[j]
                        p=next((v for v in r.get('rankings',[]) if a is not None and b is not None and sorted([a,b])==[v['start'],v['end']]),None);requested.append(dict(input_pair=[i,j],confirmed_paths=len(p['paths']) if p else 0,truncated=bool(p and p['truncated'])))
                out['requested_pair_paths']=requested
                if r['status']=='nuclear_network' and not all(v['confirmed_paths']>0 for v in requested):out['status']='requested_connections_incomplete'
                rep.event('REQUESTED_PAIR_PATHS',results=requested)
            elif task=='sp':
                r=o.energy(x);out.update(E=r['E'],electronic=r,status='energy_converged')
            elif task=='engrad':
                E,g=o.eg(x);out.update(E=E,gradient=g.tolist(),status='gradient_computed');rep.gradient(o.key(x),E,g,x) if o.reused else None
            elif task=='opt':
                x,r=minimize_molecule(o,x,m,d['gtol'],maxcycles=d['geom_maxiter']);c=r['classification'];out.update(optimization=r,status='minimum_nuclear' if r['success'] else 'inconclusive',E=c['E']);rep.classification(folder/stem,x,c,write_geometry=False)
            elif task in ('freq','optts','connect','optts-connect'):
                if task in ('optts','optts-connect'):
                    Q,_,_=chart(x,m);origin=x.copy();geom=lambda q:origin+(Q@q).reshape(origin.shape)
                    def eg(q):E,g=o.eg(geom(q));return E,Q.T@g.ravel()
                    H,_=hessian(eg,np.zeros(Q.shape[1]));v=np.linalg.eigh(H)[1][:,0];rr=refine(eg,np.zeros(Q.shape[1]),v,gtol=d['gtol']*.1,maxiter=d['geom_maxiter']);x=geom(np.asarray(rr['x']));out['refinement']=rr
                c,mode=classify(o,x,m,d['gtol'],d['hess_step'],d['ctol']);rep.classification(folder/stem,x,c,write_geometry=False);out.update(classification=c,E=c['E'],status=c['kind']+'_nuclear' if c['stationary'] else 'inconclusive')
                if task=='optts' and c['kind']!='index1':out['status']='saddle_not_confirmed'
                if task=='freq' and not c['stationary']:out['status']='frequencies_computed_nonstationary'
                if task in ('connect','optts-connect') and c['kind']=='index1':
                    br=[]
                    for step,tol in ((.18,.12),(.04,.06)):
                        for sign in (-1,1):
                            t0=descend(o,x,c,mode,m,sign,step,d['gtol'],maxiter=d['branch_maxiter'],local_tol=tol);br.append(t0)
                            from input_r13 import xyz_text
                            (folder/(stem+f'.branch{len(br)}.trj.xyz')).write_text(''.join(xyz_text(els,p['x'],f"E_Eh={p['E']}; {t0['status']}") for p in t0['path']))
                    out['branches']=br;ok=all(t['status']=='minimum_recovered' for t in br) and all(same(np.array(br[i]['x']),br[i]['classification'],np.array(br[i+2]['x']),br[i+2]['classification']) and (len(br[i]['path'])!=len(br[i+2]['path']) or any(not np.array_equal(a['x'],b['x']) for a,b in zip(br[i]['path'],br[i+2]['path']))) for i in (0,1));ok=ok and not same(np.array(br[0]['x']),br[0]['classification'],np.array(br[1]['x']),br[1]['classification']);out['status']='nuclear_connectivity' if ok else 'connectivity_inconclusive'
                elif task in ('connect','optts-connect'):out['status']='connectivity_inconclusive'
            if task!='adtssearch':
                write_xyz(folder/(stem+'.final.xyz'),els,x,out['status']+'; final geometry of requested operation')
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
    except (ValueError,OSError,KeyError) as e:
        print('ADTS INPUT/EXECUTION ERROR ['+diagnostic(str(e))[0]+']: '+str(e)+'\n'+diagnostic(str(e))[1],file=sys.stderr);sys.exit(2)
