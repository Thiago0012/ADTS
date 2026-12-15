import sys,os,time,json,traceback
from pathlib import Path
P=Path(sys.argv[1]); W=Path(__file__).parent
sys.path.insert(0,str(P/'R12'));import run_r28 as run
from contextlib import redirect_stdout,redirect_stderr
cases=[]
def inp(name,header,xyz,q=0,m=1,extra='',budget=100):
 p=W/(name+'.inp');p.write_text(f'! {header}\n%pal\n nprocs 2\nend\n%maxcore 500\n%resources\n budget {budget}\n block 128\nend\n'+extra+f'\n* xyz {q} {m}\n'+xyz+'\n*\n');return p
water='O 0 0 0\nH .9572 0 0\nH -.239987 .926627 0';h2='H 0 0 0\nH 0 0 .8';oh='O 0 0 0\nH .97 0 0';nh3='N 0 0 .02\nH .94 0 0\nH -.47 .814064 0\nH -.47 -.814064 0'
cases += [(inp('H_atom','HF STO-3G ENGRAD','H 0 0 0',m=2),0),(inp('H2_opt','HF STO-3G OPT',h2),0),(inp('H2_freq','HF STO-3G FREQ',h2),0),(inp('OH_radical','PBE0 6-31+G(d,p)-6d ENGRAD GridLebedev',oh,m=2,extra='%scf\n unrestricted true\nend'),0),(inp('water_gc2','PBE0 STO-3G ENGRAD GridLebedev ADTS-SOLV(Water-GC2)',water),0),(inp('water_LC','LC-LDA-PBEC STO-3G ENGRAD GridLebedev',water),0),(inp('water_d2','PBE STO-3G ENGRAD GridLebedev',water,extra='%method\n dispersion d2\nend'),0),(inp('NH3_ts','HF STO-3G OPTTS',nh3),0),(inp('budget_failure','HF STO-3G OPTTS',nh3,budget=1),2)]
results=[]
for p,expected in cases:
 t=time.monotonic();sys.argv=['adts',str(p)]
 try:
  with (W/(p.stem+'.console.log')).open('w') as f,redirect_stdout(f),redirect_stderr(f):ret=run.main()
 except Exception:
  ret=2;(W/(p.stem+'.exception.log')).write_text(traceback.format_exc())
 sm=p.with_suffix('.adts')/(p.stem+'.summary.json');r=json.loads(sm.read_text()) if sm.exists() else {}
 out=dict(case=p.stem,expected=expected,exit=ret,seconds=time.monotonic()-t,status=r.get('status'),E=r.get('E'),evaluations=r.get('new_evaluations'),error=r.get('error'),classification={k:r.get('classification',r.get('optimization',{}).get('classification',{})).get(k) for k in ['kind','gradient_norm','frequencies_cm1','index','near_zero','hessian_step_error']},peak_RSS_MiB=r.get('peak_RSS_MiB'))
 results.append(out);(W/'suite.json').write_text(json.dumps(results,indent=2));print(json.dumps(out),flush=True)
