import bootstrap_r12
import contextlib,io,json
b=io.StringIO()
with contextlib.redirect_stdout(b):import doctor_r30
r=json.loads(b.getvalue());r.update(version='0.27-rc1-r312',eri_backend='hermite_boys_scratch_r312 (candidate; LC unchanged)',release_scope='experimental candidate; no production claim');print(json.dumps(r,indent=2))
