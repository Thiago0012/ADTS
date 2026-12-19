"""PD01 shell. Scientific routines are imported only after dispatch."""
import argparse,hashlib,json,os,platform,shutil,signal,sys,tempfile,time,traceback,shlex
from pathlib import Path
LIB=Path(__file__).resolve().parent
BASE=LIB.parent
REL=json.loads((BASE/'share/release.json').read_text())
LABEL='ADTS '+REL['version']+' | '+REL['profile']
sys.path.insert(0,str(LIB/'vendor'))
def sha(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def check():
    import importlib.metadata as md
    for line in (BASE/'SHA256SUMS').read_text().splitlines():
        h,n=line.split('  ',1)
        if sha(BASE/n)!=h:raise ValueError('file changed '+n)
    stamp=BASE/'.adts-install.json'
    if stamp.exists():
        for n,h in json.loads(stamp.read_text())['files'].items():
            if sha(BASE/n)!=h:raise ValueError('installation mismatch '+n)
    for line in (BASE/'requirements.txt').read_text().splitlines():
        name,ver=line.split('==')
        if md.version(name)!=ver:raise RuntimeError('requires '+line)
        print(name,ver)
    import numpy,scipy.linalg,numba,llvmlite.binding,threadpoolctl
    print('OK',LABEL,platform.python_version(),platform.machine(),REL['base'])
def setup(n):
    limit=min(len(os.sched_getaffinity(0)),int(os.getenv('SLURM_CPUS_PER_TASK',str(len(os.sched_getaffinity(0))))))
    if int(os.getenv('SLURM_NTASKS','1'))>1 and 'SLURM_PROCID' in os.environ and not os.getenv('ADTS_ALLOW_MULTITASK'):
        raise ValueError('use one task per calculation')
    if not 1<=n<=limit:raise ValueError(f'requested {n} threads, allowed {limit}')
    for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS','NUMBA_NUM_THREADS']:
        os.environ[k]=str(n)
    os.environ.update(OMP_MAX_ACTIVE_LEVELS='1',OMP_DYNAMIC='FALSE')
    cache=Path(os.getenv('ADTS_CACHE',str(Path(os.getenv('XDG_CACHE_HOME',str(Path.home()/'.cache')))/'adts'))).expanduser()
    cache=cache/sha(BASE/'SHA256SUMS')[:20]
    cache.mkdir(exist_ok=True,parents=True,mode=0o700)
    if cache.is_symlink() or cache.stat().st_uid!=os.getuid() or cache.stat().st_mode&0o022:raise PermissionError('use private ADTS_CACHE')
    os.environ['NUMBA_CACHE_DIR']=str(cache.resolve())
def parse():
    p=argparse.ArgumentParser(prog='adts',description=LABEL+' · HF / PBE / PBE0 · ENGRAD OPT OPTTS FREQ IRC')
    p.add_argument('--version',action='version',version=LABEL+' '+REL['base'])
    g=p.add_mutually_exclusive_group()
    g.add_argument('--check',action='store_true',help='verify files and binary dependencies')
    g.add_argument('--self-test',action='store_true',help='native H2 energy and gradient')
    p.add_argument('input',nargs='?',type=Path)
    p.add_argument('--out',type=Path,help='new result directory (stdout is the report)')
    p.add_argument('--level',type=str.lower,choices=['standard','restart','debug'],default='standard')
    p.add_argument('--scratch',type=Path);p.add_argument('--plan',action='store_true')
    p.add_argument('--resume-from',type=Path,action='append',default=[])
    p.add_argument('--replay-only',action='store_true')
    p.add_argument('--optimizer',choices=['Q02','AB']);p.add_argument('--advanced',type=Path)
    p.add_argument('--task',choices=['optts','full','freq','connect'])
    p.add_argument('--integrator',choices=['bdf2','trap_exp']);p.add_argument('--from-ts',type=Path)
    p.add_argument('--overlap-driver',choices=['evd','ev','evr']);p.add_argument('--sc02',action='store_true')
    a=p.parse_args()
    if (a.check or a.self_test) and len(sys.argv)!=2:p.error('diagnostic commands run alone')
    if not (a.check or a.self_test or a.input):p.error('input.inp required')
    return a
def inspect_input(f):
    if f.suffix.lower()!='.inp':raise ValueError('expected .inp')
    n=1;headers=[]
    for line in f.read_text().splitlines():
        w=shlex.split(line,comments=True)
        if not w:continue
        if w[0]=='!':headers.append([s.lower() for s in w])
        if w[0].lower() in ('nprocs','threads'):n=int(w[1])
    if len(headers)!=1:raise ValueError('expected one ! header')
    return n,headers[0]
def previous(p):
    p=p.resolve()
    return p/'native' if (p/'native').is_dir() else p
def execute(a,work,opt):
    f=a.input.resolve()
    sys.path.insert(0,str(LIB/'engine/R12' if opt else LIB/'research/im01'))
    args=['adts',str(f)]
    flags=[]
    for k in ('advanced','from_ts','task','optimizer','integrator','overlap_driver'):
        v=getattr(a,k)
        if v:flags+=['--'+k.replace('_','-'),str(v)]
    if a.sc02:flags.append('--sc02')
    if a.replay_only:flags.append('--replay-only')
    if a.plan:args.append('--plan')
    if opt:
        if flags or len(a.resume_from)>1:raise ValueError('standalone OPT uses native dispatch, one optional resume source')
        args+=['--output-dir',str(work)]
        if a.resume_from:
            old=previous(a.resume_from[0])/'.adts_work'/f.stem
            if not old.is_dir() or old.is_symlink() or any(q.is_symlink() for q in old.rglob('*')):raise ValueError('bad OPT state')
            shutil.copytree(old,work/'.adts_work'/f.stem)
            args.append('--resume')
        if a.level=='debug':args+=['--report-level','DEBUG']
        sys.argv=args
        import run_r314 as native
        return native.driver.main(native.Oracle,native.Report,native.VERSION,'R31.4 Q02; SC01 gas/water; empirical nuclear workflow')
    args+=['--out',str(work),*flags]
    for src in a.resume_from:args+=['--resume-from',str(previous(src))]
    sys.argv=args
    import run
    if a.level!='debug':
        class Compact(run.native.Report):
            def _evaluation_record(self,name,record):
                # Duplicate of the checksum-protected checkpoint data.
                pass
        run.native.Report=Compact
    return run.main(r315=True)
def publish(job,work,stem,opt):
    target=work/(stem+'.results/r314/result.json' if opt else 'result.json')
    if not target.exists():return {}
    r=json.loads(target.read_text())
    for p in [target,*[work/v for v in ['ts.json','freq_cm-1.txt','H_mw.txt','stationary_check.xyz','reused.json','water.json']],*work.glob('irc_*.xyz')]:
        if p.is_file():
            with p.open('rb') as src,(job/p.name).open('xb') as dst:shutil.copyfileobj(src,dst)
    if opt:
        for ext in ['.trj.xyz','.last.grad']:
            q=work/(stem+ext)
            if q.exists():
                with q.open('rb') as src,(job/('opt'+ext)).open('xb') as dst:shutil.copyfileobj(src,dst)
    c=r.get('certificate') or {}
    print('\nRESULT',r.get('status'),r.get('protocol',''))
    for label,data in [('Energy (Eh)',c.get('E',r.get('E'))),('Gradient (Eh/bohr)',r.get('g')),('Geometry (bohr)',c.get('geometry_bohr',r.get('x'))),('Gradient norm (Eh/bohr)',c.get('gradient_norm')),('Stationary classification',c.get('kind')),('Frequencies (cm^-1)',c.get('frequencies_cm1')),('Connected',r.get('connected')),('Accounting',r.get('accounting'))]:
        if data is not None:print(label,json.dumps(data))
    for b in r.get('irc',{}).get('branches',[]):
        end=b.get('endpoint') or {}
        print('IRC sign, level, status, points, endpoint, E (Eh)',b.get('sign'),b.get('level'),b.get('status'),len(b.get('path',[])),end.get('kind'),end.get('E'))
    return r
def jobrun(a):
    start=time.monotonic();n,header=inspect_input(a.input)
    setup(n);opt='opt' in header
    scratch=a.scratch or Path(os.getenv('ADTS_SCRATCH') or os.getenv('SLURM_TMPDIR') or tempfile.gettempdir())
    if not scratch.is_dir():raise ValueError('scratch directory missing')
    if a.out:job=a.out.absolute();job.mkdir(mode=0o700)
    else:
        job=Path.cwd()/(a.input.stem+'.adts')
        try:job.mkdir(mode=0o700)
        except FileExistsError:job=Path(tempfile.mkdtemp(prefix=job.name+'-',dir=Path.cwd()))
    work=job/'native'
    tmp=Path(tempfile.mkdtemp(prefix='adts-',dir=scratch.resolve()))
    os.environ.update(ADTS_SCRATCH=str(tmp),TMPDIR=str(tmp));tempfile.tempdir=str(tmp)
    print(LABEL,REL['base'],'\nResults',job,'\nScratch',tmp,'\nThreads',n,'Level',a.level)
    print(a.input.read_text())
    if a.advanced:print('Experimental Advanced',a.advanced.read_text())
    if not a.plan and ('optts' in header or 'optts-connect' in header or 'irc' in header or 'freq' in header):
        print('TS / vibration / IRC qualification remains experimental. Check the certificate and connectivity separately.')
    if opt:print('Standalone OPT | R314 native minimum dispatcher')
    rc=1
    try:
        try:rc=execute(a,work,opt)
        finally:
            if a.level=='debug' or rc:
                log=work/((a.input.stem if opt else 'run')+'.out')
                if log.is_file():
                    with log.open() as f:shutil.copyfileobj(f,sys.stdout)
        if a.plan:
            if (work/'plan.json').exists():print((work/'plan.json').read_text())
        else:
            r=publish(job,work,a.input.stem,opt)
            if not r and not rc:raise RuntimeError('missing native result')
            if a.self_test and (abs(r['E']+1.1153806594478652)>1e-10 or abs(r['g'][1][2]-.04492880322031706)>1e-9):raise RuntimeError('H2 mismatch')
        if not rc:
            if a.level=='standard' and work.exists() and not list(work.glob('seed_*')):shutil.rmtree(work)
            if a.level!='debug':shutil.rmtree(tmp)
        return rc
    except BaseException:
        if rc==0:rc=1
        raise
    finally:
        print('Exit',rc,'seconds',round(time.monotonic()-start,4),'results',job)
def stop(sig,frame):raise KeyboardInterrupt(sig)
def main():
    os.umask(0o077)
    if sys.version_info[:2]!=(3,12) or sys.platform!='linux' or platform.machine()!='x86_64':raise RuntimeError('requires CPython 3.12 Linux x86_64')
    a=parse()
    for signum in (signal.SIGINT,signal.SIGTERM,signal.SIGUSR1,signal.SIGHUP):signal.signal(signum,stop)
    if a.check:check();return 0
    if a.self_test:
        a.input=BASE/'examples/h2.inp'
        with tempfile.TemporaryDirectory() as t:
            a.out=Path(t)/'self';rc=jobrun(a)
            if rc==0:print('SELF-TEST PASS')
            return rc
    return jobrun(a)
if __name__=='__main__':
    try:sys.exit(main())
    except KeyboardInterrupt as e:print('Interrupted. Retain native directory for recovery.',file=sys.stderr);sys.exit(128+int(e.args[0] if e.args else 2))
    except Exception as e:
        print('ADTS ERROR',e,file=sys.stderr)
        if os.getenv('ADTS_TRACE'):traceback.print_exc()
        sys.exit(1)
