import bootstrap_r12
import json,contextlib,io,importlib.util
from doctor_r22 import main
b=io.StringIO()
with contextlib.redirect_stdout(b):main()
r=json.loads(b.getvalue());r.update(version='0.40',standard_profile='R28-local-v1',d3_dependency=bool(importlib.util.find_spec('dftd3')),lc_scope='SP/ENGRAD/PLAN, <=40 AOs, gas restricted singlets',output_layout='job.adts/')
print(json.dumps(r,indent=2))
