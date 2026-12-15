import os,sys,json,contextlib,traceback,time
from pathlib import Path
root=Path(sys.argv[1]);p=Path(sys.argv[2]);sys.path.insert(0,str(root/'R12'));os.environ.setdefault('NUMBA_NUM_THREADS','4')
import run_r30
from qualify_r30 import run as qualify
from audit_r30 import run as audit
from contract_r30 import parse
rows=[]
for name,args,expected in [('H2_opt',[],0),('NH3',[],0),('H2_opt',['--resume'],0),('NH3_limit',[],2)]:
    x=p/(name+'.inp');sys.argv=['adts',str(x),*args];t=time.monotonic()
    with (p/(name+('_resume' if args else '')+'.console')).open('w') as f,contextlib.redirect_stdout(f),contextlib.redirect_stderr(f):
        try:code=run_r30.main()
        except Exception:traceback.print_exc();code=-1
    s=json.loads((p/(name+'.adts')/(name+'.summary.json')).read_text());row=dict(name=name,args=args,exit=code,expected=expected,status=s['status'],E=s.get('E'),new_evaluations=s['new_evaluations'],reused=s['reused'],seconds=time.monotonic()-t);c=s.get('classification',s.get('optimization',{}).get('classification',{}));row.update(gradient_norm=c.get('gradient_norm'),frequencies_cm1=c.get('frequencies_cm1'));rows.append(row);print(json.dumps(row),flush=True)
    (p.parent/'native_suite.json').write_text(json.dumps(rows,indent=2)+'\n')
for label,fn in [('qualify_budget',lambda:qualify(parse(p/'H2_grid.inp'),p/'qualify_budget.json',2,0)),('audit_budget',lambda:audit(parse(p/'H2_grid.inp'),p/'audit_budget.json','fd'))]:
    code=fn();rows.append(dict(name=label,exit=code,expected=2));print(label,code,flush=True)
(p.parent/'native_suite.json').write_text(json.dumps(rows,indent=2)+'\n')
assert all(r['exit']==r['expected'] for r in rows),rows
