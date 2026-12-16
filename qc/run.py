#!/usr/bin/env python3
"""ADTS-QC R31.1: reproducible regression and qualification, never a release certificate."""
import argparse, hashlib, json, math, os, platform, re, shutil, signal, subprocess, sys, time
from pathlib import Path
Q=Path(__file__).resolve().parent

def read(p):
    return json.loads(p.read_text(),parse_constant=lambda x: (_ for _ in ()).throw(ValueError('nonfinite JSON '+x)))
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,d):
    t=p.with_suffix('.tmp');t.write_text(json.dumps(d,indent=2,allow_nan=False)+'\n');os.replace(t,p)
def finite(x):
    return type(x) in (int,float) and math.isfinite(x)
def flat(x):
    if isinstance(x,list):return [v for a in x for v in flat(a)]
    if not finite(x):raise ValueError('nonfinite or missing numeric value')
    return [x]
def difference(a,b):
    a,b=flat(a),flat(b)
    if len(a)!=len(b) or not a:raise ValueError('shape mismatch')
    return max(abs(x-y) for x,y in zip(a,b))
def valid_matrix(a,n):
    return isinstance(a,list) and len(a)==n and all(isinstance(r,list) and len(r)==3 and all(finite(v) for v in r) for r in a)
def assert_case(c,d,code,timed):
    failures=[]; metrics={}
    def check(test,msg):
        if not test: failures.append(msg)
    if timed:return ['external timeout'],metrics
    check(code==c.get('exit',0),'process exit');check(d.get('exit_code')==c.get('exit',0),'summary exit');check(d.get('status')==c['status'],'scientific status')
    if failures:return failures,metrics
    if c.get('exit',0)!=0:
        check(type(d.get('new_evaluations')) is int and 0<=d['new_evaluations']<=c['max_evaluations'],'budget not respected');return failures,metrics
    check(finite(d.get('E')),'energy missing/nonfinite')
    if 'energy' in c and finite(d.get('E')):
        metrics['delta_energy_Eh']=abs(d['E']-c['energy']);check(metrics['delta_energy_Eh']<=c['energy_tol'],'energy regression')
    if c['status']=='gradient_computed':
        check(valid_matrix(d.get('gradient'),len(d.get('elements',[]))) and bool(d.get('elements')),'gradient shape/nonfinite')
    if 'reference' in c:
        check(d.get('elements')==['C','H','H','H','Cl','Cl'] and d.get('charge')==-1 and d.get('multiplicity')==1,'reference molecular identity')
        check(d.get('plan',{}).get('orbitals')==80,'reference basis dimension')
        r=read(Q/c['reference']);n=len(r['x'])
        check(valid_matrix(d.get('geometry_bohr'),n) and valid_matrix(d.get('gradient'),n),'reference geometry/gradient shape')
        if not failures:
            metrics['geometry_max_bohr']=difference(d['geometry_bohr'],r['x']);check(metrics['geometry_max_bohr']<=1e-7,'not the reference geometry')
            metrics['delta_energy_Eh']=abs(d['E']-r['E']);metrics['max_gradient_error_Eh_bohr']=difference(d['gradient'],r['g']);check(metrics['delta_energy_Eh']<=c['energy_tol'],'independent energy mismatch');check(metrics['max_gradient_error_Eh_bohr']<=c['gradient_tol'],'independent gradient mismatch')
    if c['status'] in ('minimum_nuclear','index1_nuclear'):
        k=d.get('classification') or d.get('optimization',{}).get('classification',{});idx=int(c['status']=='index1_nuclear');f=k.get('frequencies_cm1',[])
        check(k.get('stationary') is True and k.get('index')==idx and k.get('near_zero')==0 and k.get('certification')=='independent_numerical_hessian','stationary/index certificate');check(len(k.get('hessian_audits',[]))>=2,'independent stencils missing');check(finite(k.get('gradient_norm')) and k['gradient_norm']<=c['max_gradient'],'gradient convergence');check(isinstance(f,list) and len(f)==k.get('vibrational_dimension') and len(f)>0 and all(finite(v) for v in f) and sum(v<0 for v in f)==idx,'invalid spectrum')
        if c.get('frequencies') and not failures:
            metrics['max_frequency_error_cm1']=difference(sorted(f),sorted(c['frequencies']));check(metrics['max_frequency_error_cm1']<=c['freq_tol'],'frequency regression')
    return failures,metrics

def invoke(cmd,wd,timeout,env):
    start=time.monotonic();timed=False
    with (wd/'console.log').open('w') as log:
        p=subprocess.Popen(cmd,cwd=wd,env=env,stdout=log,stderr=subprocess.STDOUT,start_new_session=True)
        def stop():
            try:os.killpg(p.pid,signal.SIGTERM)
            except ProcessLookupError:pass
            try:p.wait(5)
            except subprocess.TimeoutExpired:
                try:os.killpg(p.pid,signal.SIGKILL)
                except ProcessLookupError:pass
                p.wait()
        try:code=p.wait(timeout=timeout)
        except subprocess.TimeoutExpired:timed=True;stop();code=p.returncode
        except BaseException:stop();raise
    return code,timed,time.monotonic()-start

def rotation(base,rot):
    import numpy as np
    x=np.array(base['geometry_bohr']);y=np.array(rot['geometry_bohr']);g=np.array(base['gradient']);h=np.array(rot['gradient']);n=len(x)
    if base['elements']!=rot['elements'] or not all(valid_matrix(z,n) for z in (base['geometry_bohr'],rot['geometry_bohr'],base['gradient'],rot['gradient'])):raise ValueError('rotation geometry/gradient mismatch')
    x=x-x.mean(0);y=y-y.mean(0);u,s,v=np.linalg.svd(x.T@y);D=np.eye(3);D[-1,-1]=np.linalg.det(u@v);R=u@D@v
    if s[-1]<1e-10 or np.max(abs(x@R-y))>1e-7:raise ValueError('not a full-rank rigid rotation')
    return float(np.max(np.linalg.norm(g@R-h,axis=1)))

def verify():
    for line in (Q/'DATA_SHA256SUMS').read_text().splitlines():
        h,p=line.split('  ',1)
        if sha(Q/p)!=h:raise ValueError('catalog integrity: '+p)
    return read(Q/'catalog.json')

def fingerprint(engine,launcher="adts"):
    paths=[engine/launcher,engine/'requirements.txt']+sorted(p for p in (engine/'R12').rglob('*') if p.is_file() and p.suffix not in ('.pyc','.nbc','.nbi') and '__pycache__' not in p.parts)
    # include exact bytes of native code and basis data, not generated caches
    d={str(p.relative_to(engine)):sha(p) for p in paths if p.is_file()}
    return hashlib.sha256(json.dumps(d,sort_keys=True).encode()).hexdigest(),len(d)

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--engine',type=Path);p.add_argument('--launcher',choices=['adts','adts-r312'],default='adts',help='explicit baseline/candidate executable');p.add_argument('--output',type=Path);p.add_argument('--profile',choices=['smoke','electronic','sn2','reactive','angular','all'],default='smoke');p.add_argument('--cases',nargs='+');p.add_argument('--timeout',type=float,help='per-job cap in seconds');p.add_argument('--list',action='store_true');a=p.parse_args();cat=verify();cases=cat['cases'];ids={c['id'] for c in cases}
    if a.list:
        for c in cases:print(c['id'],c['group'],c['status'],c['timeout'])
        return 0
    if not a.engine or not a.output:p.error('--engine and --output required')
    if a.timeout is not None and (not finite(a.timeout) or a.timeout<=0):p.error('invalid timeout')
    if a.cases and (len(set(a.cases))!=len(a.cases) or not set(a.cases)<=ids):p.error('unknown/duplicate case')
    eng=a.engine.resolve();root=a.output.resolve();chosen=[c for c in cases if c['id'] in a.cases] if a.cases else [c for c in cases if a.profile=='all' or c['group']==a.profile];fp,n=fingerprint(eng,a.launcher)
    if not (eng/a.launcher).is_file() or not (eng/'R12').is_dir():p.error('invalid engine root')
    root.mkdir(parents=True,exist_ok=False);env=os.environ.copy();env.update(OMP_NUM_THREADS='2',OPENBLAS_NUM_THREADS='2',MKL_NUM_THREADS='2',NUMBA_NUM_THREADS='2');env.pop('ADTS_SCRATCH',None)
    meta=dict(schema=1,scope='selected checks only; no stable-release certificate',catalog_sha256=sha(Q/'catalog.json'),engine_fingerprint=fp,engine_files=n,launcher=a.launcher,launcher_sha256=sha(eng/a.launcher),platform=platform.platform(),python=platform.python_version(),cpu=platform.processor(),affinity=sorted(os.sched_getaffinity(0)),cases=[],angular=[],release_blockers=cat['release_blockers'],status='running');out=root/'report.json';save(out,meta)
    try:
        wd=root/'doctor';wd.mkdir();code,timed,elapsed=invoke([str(eng/a.launcher),'doctor'],wd,a.timeout or 300,env);meta['doctor']=dict(exit=code,timed_out=timed,log_sha256=sha(wd/'console.log'));save(out,meta)
        if code!=0 or timed:raise RuntimeError('engine doctor did not complete')
        for name in (['contracttest','mathtest','networktest'] if not a.cases and a.profile in ('smoke','all') else []):
            wd=root/name;wd.mkdir();code,timed,elapsed=invoke([str(eng/a.launcher),name],wd,a.timeout or 300,env);meta['cases'].append(dict(id=name,status='PASS' if code==0 and not timed else 'TIMEOUT' if timed else 'FAIL',exit=code,seconds=elapsed));save(out,meta)
        summaries={}
        for c in chosen:
            name=c['id'];wd=root/name;wd.mkdir();inp=wd/(name+'.inp');shutil.copyfile(Q/c['input'],inp);code,timed,elapsed=invoke([str(eng/a.launcher),str(inp)],wd,min(c['timeout'],a.timeout) if a.timeout else c['timeout'],env);s=wd/(name+'.adts')/(name+'.summary.json');d={}
            try:
                if s.exists():d=read(s)
                failures,metrics=assert_case(c,d,code,timed)
            except (ValueError,TypeError,KeyError,AttributeError) as e:failures=[repr(e)];metrics={}
            state='TIMEOUT' if timed else 'FAIL' if failures else 'EXPECTED_REJECTION' if c.get('exit',0)!=0 else 'PASS';row=dict(id=name,status=state,exit=code,seconds=elapsed,engine_seconds=d.get('seconds'),rss_MiB=d.get('peak_RSS_MiB'),new_evaluations=d.get('new_evaluations'),observed=d.get('status'),metrics=metrics,failures=failures,input_sha256=sha(inp),summary_sha256=sha(s) if s.exists() else None);meta['cases'].append(row);save(out,meta);print(name,state,flush=True)
            if state=='PASS':summaries[name]=d
        for group in cat['angular_groups']:
            if not set(group)&set(c['id'] for c in chosen):continue
            if not all(i in summaries for i in group):meta['angular'].append(dict(group=group,status='NOT_EVALUATED'));continue
            try:
                vals=[rotation(summaries[group[0]],summaries[i]) for i in group[1:]];meta['angular'].append(dict(group=group,status='PASS' if max(vals)<=cat['angular_tol'] else 'FAIL',max_errors_Eh_bohr=vals))
            except (ValueError,ImportError,KeyError) as e:meta['angular'].append(dict(group=group,status='FAIL',error=repr(e)))
        meta['not_run']=sorted(ids-set(c['id'] for c in chosen));meta['status']='PASS_SELECTED' if all(r['status'] in ('PASS','EXPECTED_REJECTION') for r in meta['cases']) and all(r['status']=='PASS' for r in meta['angular']) else 'NOT_PASSED'
    except BaseException:
        meta['status']='INTERRUPTED';raise
    finally:
        meta['engine_unchanged']=fingerprint(eng,a.launcher)[0]==fp
        if not meta['engine_unchanged']:meta['status']='ENGINE_CHANGED'
        save(out,meta)
    return 0 if meta['status']=='PASS_SELECTED' else 2
if __name__=='__main__':sys.exit(main())
