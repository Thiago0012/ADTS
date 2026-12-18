"""Replay the complete path from authenticated native point records, no SCF allowed."""
from native_cases import *
sys.path.insert(0,str(root/'research/im01'))
if os.environ.get('IM01_ORIGINAL'):
    import importlib.util
    spec=importlib.util.spec_from_file_location('implicit',raw/'controls'/('implicit'+os.environ['IM01_ORIGINAL']+'.py'))
    module=importlib.util.module_from_spec(spec);sys.modules['implicit']=module;spec.loader.exec_module(module)
from workflow import workflow
from tempfile import TemporaryDirectory
def replay(name,source=None):
    path=raw/name
    d=read(path/'data.json')
    file=(path/'job.inp')
    assert d['input']==sha(file)
    pol=Policy(**d['policy'])
    p=raw/'audit'/path.name
    p.mkdir(parents=True,exist_ok=True)
    with TemporaryDirectory(dir=p) as tmp:
        o,m,x,rep,pl=prepare(Path(tmp),file,d['cap'],[])
        o.cache=path/'checkpoint'
        orig=o.eg
        def guarded(y):
            if not (o.cache/(o.key(y)+'.json')).is_file():raise RuntimeError('missing exact E/g: '+o.key(y))
            return orig(y)
        o.eg=guarded
        s=Session(o,m,pol,d['cap'])
        assert s.pid==d['pid'] and np.array_equal(s.m,d['m'])
        mode=source or ('trap_exp' if path.name in ['HCN','SiH2O_resume','AlOH_resume'] else 'bdf2')
        try:
            with threadpool_limits(limits=2):r=workflow(s,x,integrator=mode)
            assert o.calls==0
            assert np.array_equal(r['x'],d['result']['x'])
            save_json(p/'result.json',r)
            print(name,r['status'],s.calls,r.get('audit',{}).get('status'))
        finally:rep.close()
if __name__=='__main__':
    for n in sys.argv[1:]:replay(n)
