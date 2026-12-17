"""Paired local policies. Shared physical oracle, independent logical budgets."""
from identity import *
from reference import examine
import importlib.util,subprocess,time
import optts_r314 as candidate
Q01='53fc3bb84385f4246747a324dc0a28c744c149ff'
quota=180
def pair(r,ev,x,ch):
    base=raw/'G4/history/base.py'
    spec=importlib.util.spec_from_file_location('baseline',base)
    previous=importlib.util.module_from_spec(spec)
    sys.modules['baseline']=previous
    spec.loader.exec_module(previous)
    r['policies']={}
    def measure(z):
        e,g=ev(z)
        assert r['points'][-1]['rigid']<=1.e-7
        return e,g.reshape(z.shape)
    for tag,mod in [('Q01',previous),('Q02',candidate)]:
        t=time.monotonic()
        o=mod.Oracle(measure,budget=quota)
        s=mod.Settings(gtol=1e-5,ctol=1e-6,h=.003,radius=.08,maxiter=60,maxdist=4.)
        a=mod.molecular_refine(o,x.copy(),ch.masses,settings=s,min_pair_bohr=.35)
        a.update(seconds=time.monotonic()-t,requested=o.requests,cap=quota)
        k=(x.shape,np.ascontiguousarray(a['x']).tobytes())
        if k in o.memo:
            E,g=o.memo[k]
            a.update(E=E,gradient=norm(g))
        r['policies'][tag]=a
        save_json(raw/f'G4/{tag}.json',a)
        print(tag,a['status'],a['new_calls'],a.get('gradient'),flush=True)
def total():
    return (sum(read(f)['new_evaluations'] for f in raw.glob('*/*/run.adts/run.summary.json'))+
            sum(read(f)['attempts'] for f in raw.glob('ref/*/data.json')))
if __name__=='__main__':
    assert all(read(raw/f'G3/{n}/comparison.json')['passed'] for n in ('direct','chain'))
    assert total()+quota*2<=3500
    p=raw/'G4/history'
    p.mkdir(parents=True)
    d=Path('/workspace/SiOH4')
    rr=read(d/'privado/recibos.json')
    rows={}
    for suff in ('inp','summary.json','final.xyz','grad'):
        name='HF_TS2.'+suff
        assert sha(d/'envio'/name)==rr[name]['sha256']
        shutil.copyfile(d/'envio'/name,p/name)
        rows[name]=rr[name]
    save_json(p/'sources.json',rows)
    shutil.copy(next(Path(os.environ['PKG']).glob('evidence/OPTTS/*/HF_TS2_historical_diagnosis.json')),p)
    (p/'base.py').write_bytes(subprocess.check_output(['git','show',Q01+':engine/R12/optts_r314.py']))
    x=np.array(read(p/'HF_TS2.summary.json')['geometry_bohr'])
    s=coords((p/'HF_TS2.inp').read_text().replace('OPTTS-CONNECT','ENGRAD').replace('budget 1500',f'budget {quota*2}'),x)
    (p/'replay.inp').write_text(s)
    assert np.max(abs(native.driver.parse(p/'replay.inp')['geometry']-x))<1.e-14
    examine('Si',s,pair)
