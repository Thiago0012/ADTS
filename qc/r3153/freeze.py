from common import *
import ast
p=root/'qc/q021/bench.py'
# Use only Q02.1's pure suite generator, without its archived job dispatch.
node=next(n for n in ast.parse(p.read_text()).body if isinstance(n,ast.FunctionDef) and n.name=='suite')
namespace={'np':np}
exec(compile(ast.Module(body=[node],type_ignores=[]),str(p),'exec'),namespace)
rows=[]
for fn,x,H,v,target,tag in namespace['suite'](3140299):
    for variant in ('Q02','memory','recovery','combined'):
        t=time.perf_counter();o=Oracle(fn,400);log=[]
        try:
            if variant=='Q02':
                a=refine(o,x,tangent=v,settings=Settings(gtol=1e-7,radius=.2,maxiter=28))
                y=a['x'];status=a['status']
            else:
                a=local(o,x,log,prior=v,gtol=1e-7,variant=variant)
                y=a['z'];status=a['status']
        except BudgetExhausted:y=x;status='budget_exhausted'
        rows.append(dict(tag=tag,variant=variant,status=status,success=status=='index1' and norm(y-target)<.002,
            distance=norm(y-target),calls=o.calls,seconds=time.perf_counter()-t,log=log))
save_json(raw/'transfer021.json',rows)
