"""G4c, completion of missing central directions after the two observed vetoes."""
from silicon import *
from evidence import fingerprint_point
from search_r9 import ident
corrected='--corrected' in sys.argv
def trial(r,ev,x,ch):
    spec=importlib.util.spec_from_file_location('completion',raw/('G4/corrected.py' if corrected else 'G4/candidate.py'))
    mod=importlib.util.module_from_spec(spec)
    sys.modules['completion']=mod;spec.loader.exec_module(mod)
    r['replayed']=[]
    def measure(z):
        # Only exact immutable checkpoints on the same electronic protocol.
        key=fingerprint_point(r['protocol'],z)
        f=raw/'ref/Si/checkpoint'/(key+'.json')
        if corrected and not f.exists():f=raw/'ref/SiC/checkpoint'/(key+'.json')
        if f.exists():
            b=read(f);cs=b.pop('checksum')
            assert ident(b)==cs and b['key']==key and np.array_equal(z,b['x']) and b['protocol']==r['protocol']
            r['replayed'].append(key)
            return b['E'],np.array(b['g'])
        e,g=ev(z)
        assert r['points'][-1]['rigid']<=1e-7
        return e,g.reshape(z.shape)
    t=time.monotonic()
    o=mod.Oracle(measure,budget=quota)
    settings=mod.Settings(gtol=1e-5,ctol=1e-6,h=.003,radius=.08,maxiter=60,maxdist=4.)
    if corrected:
        from dataclasses import replace
        settings=replace(settings,transverse_correction=True)
    a=mod.molecular_refine(o,x.copy(),ch.masses,settings=settings,min_pair_bohr=.35)
    a.update(seconds=time.monotonic()-t,requested=o.requests,cap=quota)
    k=(x.shape,np.ascontiguousarray(a['x']).tobytes())
    if k in o.memo:
        E,g=o.memo[k]
        a.update(E=E,gradient=norm(g))
    tag='Q02d' if corrected else 'Q02c'
    r['policies']={tag:a}
    save_json(raw/f'G4/{tag}.json',a)
    print(a['status'],a['new_calls'],a.get('gradient'),flush=True)
if __name__=='__main__':
    reserve=3500-total()-19
    assert reserve>0
    s=(raw/'ref/Si/ref.inp').read_text()
    if corrected:s=s.replace('budget 360',f'budget {min(quota,reserve)}')
    examine('SiD' if corrected else 'SiC',s,trial)
