import sys,os
sys.path.insert(0,os.environ['ADTS_SOURCE']+'/R12');import run_r27
for n in ('lc_water','lc_silicic'):
 print('START CLI',n,flush=True);sys.argv=['adts-r27','/mnt/data/adts_r27/cli/'+n+'.inp'];r=run_r27.main();print('CLI RESULT',n,r,flush=True)
 if r not in (None,0):raise SystemExit(r)
