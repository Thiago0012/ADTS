"""Read-only runtime and capability diagnostic for the v0.27 candidate."""
import bootstrap_r12
import json,contextlib,io,importlib.metadata
from doctor_r22 import main
b=io.StringIO()
with contextlib.redirect_stdout(b):main()
r=json.loads(b.getvalue())
try:
    from dftd3.interface import ZeroDampingParam,RationalDampingParam
    ZeroDampingParam(method='pbe',atm=False);RationalDampingParam(method='pbe',atm=False)
    d3=dict(import_and_parameter_lookup='passed',version=importlib.metadata.version('dftd3'),molecular_qualification='not established')
except Exception as exc:d3=dict(import_and_parameter_lookup='unavailable_or_failed',error=str(exc),molecular_qualification='not established')
r.update(version='0.27-rc1',internal_version='0.41',standard_profile='R30-local-v1',d3=d3,lc_scope='experimental SP/ENGRAD/PLAN, <=40 AOs, gas restricted singlets',output_layout='job.adts/',release_scope='limited test candidate; not production-qualified')
print(json.dumps(r,indent=2))
