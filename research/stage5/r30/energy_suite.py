import os,sys,json,contextlib,time,traceback
from pathlib import Path
root=Path(sys.argv[1]);p=Path(sys.argv[2]);sys.path.insert(0,str(root/'R12'));os.environ.setdefault('NUMBA_NUM_THREADS','4')
import run_r30
rows=[]
for name in ('water_d2','water_lc','water_gc2'):
    x=p/(name+'.inp');sys.argv=['adts',str(x)];t=time.monotonic()
    with (p/(name+'.console')).open('w') as f,contextlib.redirect_stdout(f),contextlib.redirect_stderr(f):
        try:code=run_r30.main()
        except Exception:traceback.print_exc();code=-1
    s=json.loads((p/(name+'.adts')/(name+'.summary.json')).read_text());row=dict(name=name,exit=code,status=s['status'],E=s.get('E'),new_evaluations=s['new_evaluations'],seconds=time.monotonic()-t,error=s.get('error'));rows.append(row);print(json.dumps(row),flush=True)
    (p.parent/'energy_suite.json').write_text(json.dumps(rows,indent=2)+'\n')
assert all(r['exit']==0 for r in rows),rows
