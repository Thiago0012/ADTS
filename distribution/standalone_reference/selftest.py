"""Local installation check; not a scientific validation of the Rota C."""
import os, sys, json, subprocess, tempfile, pathlib, importlib.metadata
import numpy as np
from numba import njit, prange, set_num_threads, threading_layer
from scipy.linalg import eigh
from threadpoolctl import threadpool_limits
root = pathlib.Path(__file__).resolve().parent
expected = {'numpy':'2.3.5','scipy':'1.17.0','numba':'0.65.1','llvmlite':'0.47.0','threadpoolctl':'3.6.0'}
assert sys.version_info[:2] == (3,13)
for name,v in expected.items():
    dist=importlib.metadata.distribution(name)
    assert dist.version==v, (name,dist.version,v)
    assert (root/'runtime').resolve() in pathlib.Path(dist.locate_file('')).resolve().parents, (name,dist.locate_file(''))
assert (root/'runtime').resolve() == pathlib.Path(sys.prefix).resolve(), sys.prefix
set_num_threads(2 if len(os.sched_getaffinity(0))>=2 and int(os.environ.get('NUMBA_NUM_THREADS','2'))>=2 else 1)
@njit(parallel=True)
def parallel_sum(x):
    v=0.
    for i in prange(x.size):v+=x[i]*x[i]
    return v
assert parallel_sum(np.arange(20,dtype=float))==2470.
with threadpool_limits(limits=1):
    np.testing.assert_allclose(eigh(np.array([[2.,1.],[1.,2.]]))[0],[1.,3.],rtol=0,atol=1e-12)
assert threading_layer() == 'omp', threading_layer()
# Assert that critical loaded ELFs came from the private runtime.
paths = {line.split(maxsplit=5)[-1].strip() for line in pathlib.Path('/proc/self/maps').read_text().splitlines() if len(line.split(maxsplit=5))==6 and line.split(maxsplit=5)[-1].startswith('/')}
critical = ('libc.so.6','libm.so.6','libgomp.so','libllvmlite.so','libscipy_openblas','libstdc++.so','ld-linux-x86-64.so.2')
for name in critical:
    matching = [pathlib.Path(x) for x in paths if name in pathlib.Path(x).name]
    assert matching, ('not loaded', name)
    for x in matching:
        assert (root/'runtime').resolve() in x.resolve().parents, ('external library', x)
foreign=[x for x in paths if ('.so' in pathlib.Path(x).name or pathlib.Path(x).name.startswith('ld-linux')) and (root/'runtime').resolve() not in pathlib.Path(x).resolve().parents]
assert not foreign, ('external shared objects',foreign)
print('PASS: private Python, exact dependencies, OpenMP JIT, BLAS/LAPACK, private ELF mappings',flush=True)
# The expensive gradient compilation is optional and must run inside a compute allocation on HPC.
mode=sys.argv[1:] 
assert mode in ([],['--gradient']), 'Usage: adts selftest [--gradient]'
task='ENGRAD' if mode else 'SP'
with tempfile.TemporaryDirectory(prefix='adts_selftest_') as td:
    p=pathlib.Path(td); inp=p/'H2.inp'
    inp.write_text(f'! HF STO-3G {task}\n%resources\n memory_mib 700\n threads 1\n budget 100\nend\n* xyz 0 1\nH 0 0 0\nH 0 0 0.74\n*\n')
    env=os.environ.copy();env.pop('ADTS_SCRATCH',None);env.update(NUMBA_NUM_THREADS='1',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
    proc=subprocess.run([str(root/'adts'),str(inp)],cwd=td,env=env)
    if proc.returncode:
        if (p/'H2.out').exists(): print((p/'H2.out').read_text()[-6000:],file=sys.stderr)
        raise SystemExit(proc.returncode)
    d=json.loads((p/'H2.summary.json').read_text());assert d['exit_code']==0,d
    assert abs(d['E']-(-1.11675930750636))<1e-7,d['E']
    assert d['status']==('gradient_computed' if mode else 'energy_converged'),d['status']
    if mode:
        g=np.asarray(d['gradient']);assert g.shape==(2,3) and np.isfinite(g).all();np.testing.assert_allclose(g.sum(axis=0),0,atol=1e-8);np.testing.assert_allclose(g,[[0.,0.,-0.027679599453609482],[0.,0.,0.027679599453609705]],rtol=0,atol=1e-8)
    print('PASS: H2 '+task+'; energy = %.12f Eh'%d['E'],flush=True)
