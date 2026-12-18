from points import *
import csv
from itertools import combinations
outdir=here/'results'
def table(p,rows):
    with (outdir/p).open('w',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
        w.writeheader();w.writerows(rows)
def load(p):return json.loads(p.read_text())
def row(name,d):
    m=next((v for k,v in d['events'] if k=='OVERLAP_METRIC'),{})
    i=[v for k,v in d['events'] if k=='SCF_ITERATION']
    s=d.get('out',{})
    ctrl=s.get('scf_control',{});aud=ctrl.get('electronic_audit',{})
    return dict(case=name,status='PASS' if s else 'FAIL',driver=d['settings']['overlap_driver'],
       guess=next((v['kind'] for k,v in d['events'] if k=='SCF_GUESS'),None),
       it=len(i),residual=i[-1]['residual'] if i else None,last_E_Eh=i[-1]['E_Eh'] if i else None,
       energy=s.get('E'),g=s.get('gradient_norm'),metric2=m.get('metric_2'),metricF=m.get('metric_fro'),
       kappa=m.get('condition'),rank=m.get('rank'),gap=ctrl.get('orbital_gaps_Eh',[None])[0],
       tr=aud.get('trace'),idempotency=aud.get('rhf_idempotency'),raw=aud.get('rhf_raw'),
       transformed=aud.get('rhf_transformed'),stability=(ctrl.get('stability') or {}).get('status'),
       scf_s=d.get('scf_s'),elapsed_s=d['elapsed'],peak_KiB=d['peak_KiB'],id=d['id'],
       error=d.get('error','').strip().split('\n')[-1])
def pair(a,b):
    if 'out' not in a or 'out' not in b:return dict(status='INCONCLUSIVE')
    u,v=a['out'],b['out']
    de=abs(u['E']-v['E']);dg=norm(np.array(a['g'])-b['g']);dp=norm(np.array(a['P'])-b['P'])
    return dict(dE=de,dg=dg,dP=dp,status='PASS' if de<=1e-8 and dg<=1e-6 and dp<1e-5 else 'INCONCLUSIVE')
def fixed():
    data={p.stem:load(p) for p in sorted((work/'failed_points').glob('*.json'))}
    table('CORE_SCF.csv',[row(k,d) for k,d in data.items()])
    pairs={}
    for name in ['cis','SiH2O_path']:
        for dr in ['evr','evd','ev']:
            for guess in ['cold','warm']:
                k=f'{name}_{dr}_{guess}'
                pairs[k]=pair(data[k],data[name+'_evd_cold'])
    dump(outdir/'CORE_FIXED.json',pairs)
def control():
    data={p.stem:load(p) for p in sorted((work/'matrix').glob('*.json'))}
    table('CORE_MATRIX.csv',[row(k,d) for k,d in data.items()])
    pairs={}
    for k in data:
        if k.endswith('_evd'):
            pairs[k[:-4]]={a+'-'+b:pair(data[k[:-3]+a],data[k[:-3]+b]) for a,b in combinations(['evd','evr','ev'],2)}
    timing={}
    for dr in ['evd','evr','ev']:
        ds=[load(work/'timing'/f'{i}_{dr}.json') for i in (1,2,3)]
        def stats(x):return dict(median=np.median(x),mad=np.median(abs(np.array(x)-np.median(x))),values=x)
        timing[dr]=dict(scf_s=stats([z['scf_s'] for z in ds]),total_s=stats([z['elapsed'] for z in ds]),
                diag_s=stats([z['out']['scf_control']['metric']['seconds'] for z in ds]),
                rss_KiB=stats([z['peak_KiB'] for z in ds]))
    pairs['threads']=pair(load(work/'timing/threads2.json'),load(work/'timing/3_evd.json'))
    dump(outdir/'CORE_PAIRS.json',pairs)
    dump(outdir/'CORE_TIMING.json',timing)
if __name__=='__main__':
    fixed()
    if '--fixed' not in sys.argv:control()
