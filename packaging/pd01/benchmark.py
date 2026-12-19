"""Run a single benchmark lane, one child per observation. Linux waitid + wait4."""
from pathlib import Path
import os,subprocess,sys,time,json
root=Path(sys.argv[1]).resolve()
out=Path(sys.argv[2]).resolve()
orig=len(sys.argv)>3 and sys.argv[3]=='original'
inp=Path(__file__).resolve().parent/'examples' if orig else root/'examples'
out.mkdir(parents=True,exist_ok=True)
os.chdir(out)
env=dict(os.environ,NUMBA_NUM_THREADS='1',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',NUMBA_CACHE_DIR=str(out/'jit'),PYTHONDONTWRITEBYTECODE='1',PYTHONNOUSERSITE='1')
def run(case,name,*options):
    f=inp/(name+'.inp')
    if orig:
        cmd=[sys.executable,str(root/'research/im01/run315.py'),str(f),'--out',case,*options]
        if name=='opt':cmd=[sys.executable,str(root/'engine/R12/run_r314.py'),str(f),'--output-dir',case]
    else:cmd=[str(root/'bin/adts'),str(f),'--out',case,*options]
    if (out/(case+'.metrics')).exists():return
    t=time.perf_counter()
    with open(case+'.out','wb') as stream:
        p=subprocess.Popen(cmd,stdout=stream,stderr=subprocess.STDOUT,env=env)
        os.waitid(os.P_PID,p.pid,os.WEXITED|os.WNOWAIT)
        io={}
        _,s,r=os.wait4(p.pid,0);p.returncode=os.waitstatus_to_exitcode(s)
    io=dict(blocks_in=r.ru_inblock,blocks_out=r.ru_oublock)
    files=[q for q in (out/case).rglob('*') if q.is_file()]+[out/(case+'.out')]
    m=dict(case=case,exit=p.returncode,wall=time.perf_counter()-t,cpu=r.ru_stime+r.ru_utime,rss_kib=r.ru_maxrss,files=len(files),bytes=sum(q.stat().st_size for q in files),**io)
    Path(case+'.metrics').write_text(json.dumps(m))
    print(case,p.returncode,round(m['wall'],3),flush=True)
for i in range(3):run('plan'+str(i),'h2','--plan')
run('cold','h2')
for i in range(3):run('warm'+str(i),'h2')
for k in ['opt','PBE','PBE0','sc01','sc02']:run(k,k)
run('nh3','nh3')
for k in ('MR','ADV'):run(k,'nh3','--advanced',str(inp/(k+'.json')))
for k in ('freq','irc'):run(k,k,'--from-ts','nh3/ts.json')
