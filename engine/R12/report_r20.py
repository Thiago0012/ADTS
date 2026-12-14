"""Human report and lossless event stream. Numerical engine remains R12."""
import csv, datetime, hashlib, json, os, time, uuid, shutil
from pathlib import Path
import numpy as np
from search_r9 import dump, K
from input_r13 import xyz_text
from report_r13 import Report as LegacyReport


def atomic_text(p, s):
    p=Path(p); p.parent.mkdir(parents=True,exist_ok=True)
    tmp=p.with_name(p.name+'.tmp'); tmp.write_text(s,encoding='utf-8'); os.replace(tmp,p)


def csv_snapshot(p,header,rows):
    import io
    f=io.StringIO(newline='');w=csv.writer(f);w.writerow(header);w.writerows(rows);atomic_text(p,f.getvalue())


def safe(s):
    return ''.join(c if c.isascii() and (c.isalnum() or c in '-_') else '_' for c in str(s))[:80] or 'unknown'


def diagnostic(message):
    s=message.lower()
    if 'scf' in s and ('fail' in s or 'converg' in s):return 'ADTS-SCF-001','Inspect SCF history, charge, multiplicity and electronic initial guess. Do not assume convergence.'
    if 'memory' in s or 'mib exceeds' in s:return 'ADTS-RES-001','Inspect effective memory and scheduler allocation; increase resources, not numerical tolerances.'
    if 'disk' in s or 'space' in s or 'quota' in s:return 'ADTS-RES-002','Check free scratch space and user quota; preserve completed checkpoints.'
    if 'keyboardinterrupt' in s or 'signal' in s:return 'ADTS-RUN-001','Check scheduler or interruption. Resume only with identical input and build.'
    if 'checkpoint' in s or 'identity' in s:return 'ADTS-CHK-001','Check input and build identity. Do not delete or edit original checkpoint files.'
    if 'budget' in s:return 'ADTS-SEARCH-001','Evaluation budget exhausted. Inspect partial results; a complete search was not demonstrated.'
    return 'ADTS-RUN-002','Inspect logs/events.jsonl and traceback; preserve the input and completed results.'

BANNER=r'''
                 ___        /\        ___
     ___________/   \______/  \______/   \___________
                           *
             _    ____ _____ ____
            / \  |  _ \_   _/ ___|
           / _ \ | | | || | \___ \
          / ___ \| |_| || |  ___) |
         /_/   \_\____/ |_| |____/

           A D A P T I V E   T R A N S I T I O N
                     S T A T E   S E A R C H
     Independent electronic structure and reaction pathway engine
                   Version 0.32 | Revision R20-ERI
'''

class Report(LegacyReport):
    def __init__(self,folder,stem,els,resume=False,level='NORMAL'):
        self.folder=Path(folder);self.stem=stem;self.els=els;self.t=time.monotonic();self.resume=resume;self.context='single_structure';self.level=level;self.session=uuid.uuid4().hex;self.eval=None;self.scf_t=None;self.last_scf_t=None;self.endpoint=None;self.phase_times={};self.progress={}
        self.results=self.folder/(stem+'.results');self.logs=self.folder/(stem+'.logs');self.logs.mkdir(exist_ok=True)
        # Replayed graphs can differ until rebuilt; never leave old routes in a current snapshot.
        if resume and self.results.exists():
            archive=self.logs/'previous_results';archive.mkdir(exist_ok=True)
            self.results.rename(archive/('before_'+self.session))
        self.results.mkdir(exist_ok=True)
        self.out=self.path('.out');self.stream=self.out.open('a' if resume else 'x',buffering=1,encoding='utf8');self.events=(self.logs/'events.jsonl').open('a' if resume else 'x',buffering=1,encoding='utf8')
        self.line(BANNER);self.section('01 | PROGRAM INFORMATION');self.line(f'Job: {stem}\nSession: {self.session}\nReport level: {level}\nStarted: {datetime.datetime.now().astimezone().isoformat()}\nMode: '+('RESUME / replay complete checkpoints' if resume else 'NEW JOB'))
        self.event('RESUMED_SESSION' if resume else 'ADTS_VERSION',version='0.32')
    def section(self,title):self.line('\n'+'='*82+'\n'+title.center(82)+'\n'+'='*82)
    def line(self,s):super().line(s)
    def event(self,stage,**kw):
        now=time.monotonic()-self.t
        if stage=='ENDPOINT_OPTIMIZATION':self.context=kw['label'];self.endpoint=f"END_{kw['index']:03}_{safe(kw['label'])}"
        if stage=='PAIR_SEARCH':self.context=f"pair_{kw['start']:03}_{kw['end']:03}";self.endpoint=None
        if stage=='EVALUATION_BEGIN':self.eval=kw['evaluation'];self.progress={}
        record=dict(schema_version=1,session=self.session,elapsed_s=now,event=stage,context=self.context,evaluation_id=self.eval,data=kw)
        self.events.write(json.dumps(record,default=lambda x:x.item() if isinstance(x,np.generic) else x.tolist() if isinstance(x,np.ndarray) else str(x),allow_nan=False)+'\n');self.events.flush()
        if stage=='JOB_START':
            self.section('02 | CALCULATION SETUP');self.line('\n'.join(f'{k.replace("_"," ").title():25s}: {v}' for k,v in kw.items()));return
        if stage=='RESOURCE_PLAN':
            self.section('04 | COMPUTATIONAL RESOURCES AND SYSTEM SIZE');self.line('\n'.join(f'{k.replace("_"," "):48s}: {v}' for k,v in kw.items()));return
        if stage=='EVALUATION_BEGIN':
            self.section(f"ELECTRONIC EVALUATION {kw['number']:05d} | {self.context} | {kw['task']}");self.line('Evaluation ID: '+kw['evaluation']);return
        if stage=='ENDPOINT_OPTIMIZATION':self.section(f"GEOMETRY OPTIMIZATION | ENDPOINT {kw['index']:03d}: {kw['label']}");return
        if stage=='PAIR_SEARCH':self.section(f"ADAPTIVE PATHWAY EXPLORATION | ENDPOINTS {kw['start']} -> {kw['end']}");return
        if stage=='SCF_BEGIN':
            self.section('SELF-CONSISTENT FIELD');self.scf_t=now;self.last_scf_t=now;self.line(f"Maximum cycles: {kw['maxiter']} | Energy tolerance: 1.0E-10 Eh | Residual tolerance: 1.0E-08\n{'Cycle':>6} {'Total energy (Eh)':>24} {'Delta E (Eh)':>16} {'Residual':>15} {'Wall (s)':>10}\n"+'-'*77);return
        if stage=='SCF_ITERATION':
            dt=now-self.last_scf_t if self.last_scf_t is not None else 0.;self.last_scf_t=now;de=kw.get('delta_E_Eh');ds='--' if de is None else f'{de:.6E}';self.line(f"{kw['iteration']:6d} {kw['E_Eh']:24.13f} {ds:>16} {kw['residual']:15.6E} {dt:10.2f}");return
        if stage=='SCF_CONVERGED':self.line(f"{'-'*77}\nSCF CONVERGED IN {kw['iterations']} ITERATIONS\nResidual: {kw['residual']:.6E} | SCF wall time: {now-self.scf_t:.2f} s");return
        if stage=='ELECTRONIC_RESULT':self.line(f"Electronic residual: {kw['residual']:.6E}\nSpin expectation <S^2>: {kw['S2']:.9E}\nElectrostatic solvation contribution (Eh): {kw['solvation_Eh']:.12f}");return
        if stage=='GEOMETRY_OPTIMIZATION_CYCLE':self.line(f"Geometry outer cycle {kw['cycle']:04d} | E = {kw['E_Eh']:.12f} Eh | Cartesian gradient norm = {kw['norm_Eh_per_bohr']:.6E} Eh/bohr");return
        if stage=='NUCLEAR_CLASSIFICATION':
            self.section('STATIONARY POINT CLASSIFICATION');self.line(f"Kind: {kw['kind']} | Hessian index: {kw['index']} | Near-zero modes: {kw['near_zero']}\nEnergy (Eh): {kw['E_Eh']:.12f}\nCartesian gradient norm (Eh/bohr): {kw['gradient_norm']:.6E}\nProjected Hessian step error: {kw['hessian_step_error']}\nMode     Frequency (cm^-1)\n"+'\n'.join(f'{i+1:4d} {v:18.6f}'+('  imaginary' if v<0 else '') for i,v in enumerate(kw['frequencies_cm1'])));return
        if stage=='ERROR':
            code,action=diagnostic(kw.get('message',''));self.section('EXECUTION DIAGNOSTIC');self.line(f"ERROR [{code}]\nContext: {self.context}\nEvaluation: {self.eval}\nReported cause: {kw.get('message')}\nRecommended action: {action}\nCompleted checkpoints retained where successfully written.");return
        if stage=='FINAL_STATUS':
            self.section('FINAL SCIENTIFIC AND COMPUTATIONAL SUMMARY')
            self.line('A completed operation does not prove global pathway coverage or external numerical agreement.\nStatus: '+str(kw.get('status')))
        if stage=='REQUESTED_PAIR_PATHS':
            self.section('REQUESTED ENDPOINT CONNECTIVITY');self.line('Number of confirmed nuclear paths for each requested pair; zero means incomplete connectivity.');
        if stage=='GRADIENT_PLAN':self.section('ANALYTICAL CARTESIAN GRADIENT');self.line('One-body, two-body, exchange-correlation and continuum terms as applicable.')
        if stage=='GRADIENT_COMPLETE':self.line(f"Gradient completed | norm = {kw['norm_Eh_per_bohr']:.9E} Eh/bohr | max component = {kw['max_abs_Eh_per_bohr']:.9E} Eh/bohr");
        if stage in ('DISK_CHECK','PES_SAMPLE') and self.level!='DEBUG':return
        if stage in ('CHOLESKY_PROGRESS','CHOLESKY_REVERSE','GRADIENT_TWO_BODY_PROGRESS','SOLVENT_POTENTIAL_PROGRESS','SOLVENT_GRADIENT_ELECTRONIC_PROGRESS') and self.level=='NORMAL':
            done=kw.get('done',kw.get('rank',0));total=kw.get('total'); bucket=int(done*10/total) if total else done//250
            if self.progress.get(stage)==bucket and done!=total:return
            self.progress[stage]=bucket
        if stage.endswith('_BEGIN'):self.phase_times[stage[:-6]]=now
        if stage.endswith('_COMPLETE') and stage[:-9] in self.phase_times:kw=dict(kw,phase_wall_s=round(now-self.phase_times[stage[:-9]],2))
        self.line(f'[{now:12.2f} s] {stage.replace("_"," ")}'+(' | '+' | '.join(f'{k}={v}' for k,v in kw.items()) if kw else ''))
    def effective(self,d,structures):
        self.section('03 | EFFECTIVE THEORETICAL MODEL');self.line('\n'.join(f'{k:25s}: {d.get(k)}' for k in ('scf_mode','stability_check','grid_cache','method','basis','charge','mult','unrestricted','ax','grid','dielectric','surface_scheme','surface_n','surface_gamma','chol_tol','adjoint_mode','derivative_budget','gtol','ctol','hess_step','geom_maxiter','budget','threads','block','memory_mib')));self.line(('Continuum model: ADTS (not SMD). GC2 and nonpolar profiles remain experimental.' if d['dielectric'] is not None else 'Solvation: not requested.')+' Coordinates in angstrom; energy in Eh; gradients in Eh/bohr.');self.line('Electronic model: '+('Hartree-Fock' if d['method']=='hf' else 'Kohn-Sham DFT')+'; '+('unrestricted' if d['unrestricted'] else 'restricted/RO as implemented')+'; exact exchange: '+str(1.0 if d['method']=='hf' else d['ax'] if d['method']=='pbe0' else 0.0));self.line('CPU affinity: '+str(len(os.sched_getaffinity(0)) if hasattr(os,'sched_getaffinity') else os.cpu_count()))
        self.line('Cholesky pivot policy: '+('fixed explicit anchor, residual checked per geometry' if d.get('fixed_pivots') is not None else 'adaptive, changes may affect derivatives'))
        if d.get('solvation'):
            self.section('ADTS-SOLV | RESOLVED MODEL PARAMETERS');self.line(json.dumps(d['solvation'],indent=2,sort_keys=True));self.event('SOLVATION_MODEL',**d['solvation'])
        for i,(label,x) in enumerate(structures):
            p=self.results/'endpoints'/f'END_{i:03}_{safe(label)}'/'initial.xyz';atomic_text(p,xyz_text(self.els,x,'input endpoint; coordinates=angstrom'))
    def table(self,path,header,row):
        # Legacy public energy table is append-only; avoid duplicate records on replay.
        if path==self.path('.energies.csv') and path.exists():
            with path.open(newline='') as f:
                if any(r[:2]==[str(row[0]),str(row[1])] for r in csv.reader(f)):return
        super().table(path,header,row)
    def scf(self,key,x,out):
        super().scf(key,x,out)
    def opt(self,cycle,x,e,gn):
        self.event('GEOMETRY_OPTIMIZATION_CYCLE',cycle=cycle,E_Eh=e,norm_Eh_per_bohr=gn)
        p=self.results/'endpoints'/(self.endpoint or 'single_structure')/'sessions'/self.session;p.mkdir(parents=True,exist_ok=True)
        self.table(p/'convergence.csv',['outer_cycle','E_Eh','gradient_norm_Eh_per_bohr'],[cycle,e,gn])
        with (p/'optimization.trj.xyz').open('a') as f:f.write(xyz_text(self.els,x,f'context={self.context} session={self.session} outer_cycle={cycle} E_Eh={e:.14f}; coordinates=angstrom; outer rechart cycles, not all inner optimizer steps'))
    def sample(self,pair,label,s):
        p=self.results/'sampling'/f'END_{pair[0]:03}_END_{pair[1]:03}'/safe(label)/self.session;p.mkdir(parents=True,exist_ok=True)
        with (p/'sampling.trj.xyz').open('a') as f:f.write(xyz_text(self.els,s['cartesian_bohr'],f"t={s['t']} E_Eh={s['E']}; coordinates=angstrom; raw sample, not MEP"))
        self.table(p/'sampling.csv',['t','E_Eh','gradient_chart','transverse_gradient_chart'],[s['t'],s['E'],s['gradient'],s['perp']]);self.event('PES_SAMPLE',pair=pair,path=label,t=s['t'],E_Eh=s['E'],transverse=s['perp'])
    def network(self,r):
        # All numeric graph content remains native. Export independently identified structures and routes.
        p=self.results/'network';p.mkdir(parents=True,exist_ok=True);dump(p/'network.json',r)
        self.event('NETWORK_UPDATE',status=r['status'],nodes=len(r['nodes']),edges=len(r['edges']),pairs=len(r['pairs']))
        def geom(p,x,comment):atomic_text(p,xyz_text(self.els,x,comment+'; coordinates=angstrom'))
        for i,a in enumerate(r['endpoints']):
            dest=self.results/'endpoints'/f"END_{i:03}_{safe(a['label'])}";dest.mkdir(parents=True,exist_ok=True);geom(dest/'final.xyz',a['x'],a['classification']['kind']);dump(dest/'properties.json',a)
        minimum_classifications={}
        for a in r['endpoints']:
            if a.get('node') is not None and np.array_equal(r['nodes'][a['node']]['x'],a['x']):minimum_classifications[a['node']]=a['classification']
        for i,n in enumerate(r['nodes']):
            dest=self.results/'stationary_points'/f'MIN_{i:03}';dest.mkdir(parents=True,exist_ok=True);geom(dest/'geometry.xyz',n['x'],f"E_Eh={n['E']}; representative minimum");dump(dest/'properties.json',dict(n,classification=minimum_classifications.get(i)));
            if i in minimum_classifications:self.classification(dest/'classification',n['x'],minimum_classifications[i],write_geometry=False)
        candidates={}
        for pair in r['pairs']:
            a,b=pair['endpoints']
            for j,c in enumerate(pair.get('candidates',[])):
                dest=self.results/'candidates'/f'PAIR_{a:03}_{b:03}_CAND_{j:03}';dest.mkdir(parents=True,exist_ok=True);candidates[(a,b,j)]=(dest,c)
                geom(dest/'geometry.xyz',c['x'],c['classification']['kind']);dump(dest/'properties.json',dict(c,export_status=('verified_branch_agreement' if c['verified'] else 'not_index1' if c['classification']['kind']!='index1' else 'not_verified_or_pending')));self.classification(dest/'classification',c['x'],c['classification'],write_geometry=False)
                for k,branch in enumerate(c.get('branches',[])):
                    atomic_text(dest/f'branch_{k:02}.trj.xyz',''.join(xyz_text(self.els,t['x'],f"frame={i} E_Eh={t['E']:.14f}; coordinates=angstrom; downhill branch, not certified IRC; status={branch['status']}") for i,t in enumerate(branch['path'])))
            for j,tr in enumerate(pair.get('paths',[])):
                samples=tr['samples'];dest=self.results/'sampling'/f'END_{a:03}_END_{b:03}'/f'TRACE_{j:03}';dest.mkdir(parents=True,exist_ok=True)
                atomic_text(dest/'trace.trj.xyz',''.join(xyz_text(self.els,s['cartesian_bohr'],f"t={s['t']} E_Eh={s['E']}; coordinates=angstrom; sampled trace, not certified MEP") for s in samples));csv_snapshot(dest/'trace.csv',['t','E_Eh','transverse_gradient_chart'],[(s['t'],s['E'],s['perp']) for s in samples])
        for i,e in enumerate(r['edges']):
            dest=self.results/'stationary_points'/f'TS_{i:03}';dest.mkdir(parents=True,exist_ok=True);geom(dest/'geometry.xyz',e['x'],f"E_Eh={e['E']}; {e['status']}");source=candidates.get(tuple(e['source']));dump(dest/'properties.json',dict(e,candidate_path=os.path.relpath(source[0],dest) if source else None))
            if source:
                self.classification(dest/'classification',e['x'],source[1]['classification'],write_geometry=False)
                for k,b in enumerate(source[1].get('branches',[])[:2]):
                    n=e['ends'][k]
                    if n not in minimum_classifications and 'x' in b and np.array_equal(r['nodes'][n]['x'],b['x']):
                        mdir=self.results/'stationary_points'/f'MIN_{n:03}';minimum_classifications[n]=b['classification'];dump(mdir/'properties.json',dict(r['nodes'][n],classification=b['classification']));self.classification(mdir/'classification',b['x'],b['classification'],write_geometry=False)
        csv_snapshot(p/'nodes.csv',['node_id','E_Eh'],[(f'MIN_{i:03}',n['E']) for i,n in enumerate(r['nodes'])]);csv_snapshot(p/'edges.csv',['edge_id','from','to','E_TS_Eh','status'],[(f'TS_{i:03}',*e['ends'],e['E'],e['status']) for i,e in enumerate(r['edges'])]);rows=[]
        for ranked in r.get('rankings',[]):
            for rank,route in enumerate(ranked['paths'],1):
                ns,es=route['nodes'],route['edges'];pid='PATH_'+hashlib.sha256(json.dumps([ns,es]).encode()).hexdigest()[:12];dest=self.results/'mechanisms'/pid;dest.mkdir(parents=True,exist_ok=True);seq=[];segments=[]
                for j,n in enumerate(ns):
                    node=r['nodes'][n];seq.append((f'MIN_{n:03}',node['x'],node['E']))
                    if j<len(es):
                        idx=es[j];edge=r['edges'][idx];seq.append((f'TS_{idx:03}',edge['x'],edge['E']));source=candidates.get(tuple(edge['source']))
                        branches=[]
                        if source:
                            for k,b in enumerate(source[1].get('branches',[])):
                                branches.append(dict(file=os.path.relpath(source[0]/f'branch_{k:02}.trj.xyz',dest),direction_from_TS=b.get('sign'),terminal_node=edge['ends'][k%2],status=b['status'],integration_step=b.get('step')))
                        segment=dict(edge_id=f'TS_{idx:03}',from_node=n,to_node=ns[j+1],candidate_path=os.path.relpath(source[0],dest) if source else None,branch_files=[b['file'] for b in branches],branches=branches,note='Native downhill branches from saddle; not concatenated, not certified IRC or MEP.')
                        segments.append(segment)
                        (dest/'segments').mkdir(exist_ok=True);dump(dest/'segments'/f'SEG_{j:03}.json',dict(segment,path_reference_base='path directory (parent of segments/)'))
                ref=seq[0][2];csv_snapshot(dest/'profile.csv',['sequence_index','point_id','E_Eh','relative_E_kcal_mol','reference_point'],[(j,k,e,(e-ref)*K,seq[0][0]) for j,(k,x,e) in enumerate(seq)]);atomic_text(dest/'stationary_points.xyz',''.join(xyz_text(self.els,x,f'{k} E_Eh={e:.14f}; coordinates=angstrom; discrete graph sequence, NOT trajectory') for k,x,e in seq));dump(dest/'path.json',dict(schema_version=1,path_id=pid,route=route,rank=rank,segments=segments,enumeration_truncated=ranked['truncated'],session=self.session,note='Electronic bottleneck, not kinetic rate or proof of global completeness; IDs are scoped to this network snapshot'));rows.append([pid,rank,ranked['start'],ranked['end'],route['barrier_kcal'],ranked['truncated']])
        csv_snapshot(p/'paths.csv',['path_id','rank','start','end','electronic_barrier_kcal_mol','enumeration_truncated'],rows)
        if rows:self.section('REACTION NETWORK | ELECTRONIC PATH RANKING');self.line('\n'.join(f'{a} | rank {b} | {c} -> {d} | electronic barrier {e:.6f} kcal/mol | truncated={f}' for a,b,c,d,e,f in rows))
    def finalize(self,out):
        manifest=[]
        for p in sorted(self.results.rglob('*')):
            if p.is_file() and p.name!='manifest.json':manifest.append(dict(path=str(p.relative_to(self.results)),bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
        root_files=[]
        for f in sorted(self.folder.glob(self.stem+'.*')):
            if f.is_file() and f.suffix!='.out':root_files.append(dict(path=f.name,bytes=f.stat().st_size,sha256=hashlib.sha256(f.read_bytes()).hexdigest()))
        dump(self.results/'manifest.json',dict(schema_version=1,session=self.session,status=out['status'],files=manifest,root_files=root_files,note='Live out and event streams excluded; previous result sessions archived separately'));self.line(f'Result directory: {self.results.name}/\nStructured events: {self.logs.name}/events.jsonl\nCheckpoint directory: .adts_work/{self.stem}/\nManifest: {self.results.name}/manifest.json')
    def close(self):self.events.close();super().close()
