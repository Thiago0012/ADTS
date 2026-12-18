"""Same native input and electronic regime as the first precision test, sealed prefix only."""
from pathlib import Path
import os,sys,shutil,json
lab=Path(os.environ['LAB']);root=lab/'tight';p=lab/'raw/controls'
sys.path[:0]=[str(root/'research/im01')]
from run import native,Session,Policy,workflow,save_json,np,export
from syntax import translate
from run import KEYS
from threadpoolctl import threadpool_limits
def test():
    src=p/'precision';dest=p/'rescue';dest.mkdir(exist_ok=False)
    inp=Path('qc/im01/inputs/precision.inp')
    f=dest/'effective.inp';f.write_text(translate(inp)[0])
    (dest/'input.inp').write_bytes(inp.read_bytes())
    d=native.driver.parse(f);native.Oracle.resolve_profile(d)
    res=native.driver.JobResources(d['memory_mib'],dest,d['block'])
    assert native.driver.resource_plan(native.driver.plan(d,res),d)['plan_passed']
    pol=json.loads((src/'policy.json').read_text())
    policy=Policy(**pol['policy']);x=np.array(d['geometry'])
    cfg={k:d[k] for k in KEYS}
    cfg.update(name=d['basis'],grid=tuple(d['grid']),res=res,initial_geometry=x.copy(),scf_residual_tol=1.e-11)
    els=d['elements'];report=native.Report(dest,'run',els,False,'NORMAL');res.reporter=report.event
    native.driver.set_num_threads(d['threads'])
    o=native.Oracle(els,cfg,dest,d['budget'],report)
    assert o.pid==pol['pid']
    count=json.loads((src/'seed_00/result.json').read_text())['accounting']['attempted_new_Eg']
    import csv,resource,time
    with (src/'run.energies.csv').open() as fp:
        keys=[r['evaluation'] for r in csv.DictReader(fp) if r['stage']=='GRADIENT_COMPLETE'][:count]
    assert len(keys)==count
    for key in keys:shutil.copyfile(src/'checkpoint'/(key+'.json'),o.cache/(key+'.json'))
    save_json(dest/'policy.json',dict(pol,prefix=keys,scope='seed 0 only'))
    t=time.monotonic()
    try:
        s=Session(o,[native.driver.MASS[e] for e in els],policy,d['budget'])
        with threadpool_limits(limits=d['threads']):
            r=workflow(s,x,'full','Q02','bdf2',dest/'ts.json')
        r.update(seconds=time.monotonic()-t,peak_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        save_json(dest/'result.json',r);export(dest,els,r)
        print(r['status'],r['accounting'])
    finally:report.close()
if __name__=='__main__':test()
