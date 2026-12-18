"""Independent IM01 checks plus solvent-specific checkpoint and PES audit."""
from pathlib import Path
import hashlib,sys,os,json,csv
import numpy as np
root=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(root/'qc/im01'))
from evidence import validate,check,read,compare,save_json
lab=Path(os.environ['LAB']);raw=lab/'raw';out=lab/'tables';out.mkdir(exist_ok=True)
ref={a['case']:a for a in csv.DictReader(open(root/'qc/im01/results/IM01_VALIDATED.csv'))}
def records(folder,n,pid,limit=1.e-8):
    rows=[]
    for f in sorted((folder/'checkpoint').glob('*.json')):
        if f.name.endswith('.scf.json'):continue
        d=read(f);el=d['electronic'];m=el['solvent_meta']
        assert d.pop('checksum')==hashlib.sha256(json.dumps(d,sort_keys=True,default=str).encode()).hexdigest()
        assert d['protocol']==pid and f.stem==d['key']==hashlib.sha256(pid.encode()+np.array(d['x'],dtype='<f8').tobytes()).hexdigest()
        assert el['dielectric']==78.4 and m['model']=='ADTS-SOLV-Water-SC01' and m['scheme']=='sc01'
        assert m['surface_points']==n*len(d['x']) and el['molecular_frame']['scheme']=='SC01-simplex-polar-Oh-v1'
        assert 0<=el['residual']<limit and min(el['scf_control']['orbital_gaps_Eh'])>0
        assert abs(m['surface_residual'])<1.e-10 and m['electrostatic_energy']==el['solvation_electrostatic']
        assert d['E']==el['E'] and np.all(np.isfinite(d['g']))
        rows.append([el['iterations'],el['residual'],abs(m['surface_residual']),el['solvation_electrostatic']])
    if not rows:return {'Eg':0}
    a=np.array(rows)
    return dict(Eg=len(rows),mean_it=a[:,0].mean(),max_it=a[:,0].max(),max_scf=a[:,1].max(),max_surface=a[:,2].max(),min_el_Eh=a[:,3].min(),max_el_Eh=a[:,3].max())
def audit(name):
    p=raw/name;r=read(p/'result.json');pol=read(p/'policy.json')
    pid=pol['pid'];profile=read(p/'water.json')
    s=dict(status=r['status'],time_s=r['seconds'],peak_KiB=r['peak_KiB'],local=r['local'],connected=r['connected'],pid=pid,grid=profile['nodes'])
    s.update(records(p,profile['nodes'],pid,pol['options'].get('scf_residual_tol',1.e-8)))
    if 'accounting' in r:
        s.update(new=r['accounting']['native_new_evaluations'])
        assert s['Eg']==r['accounting']['unique_successful_Eg']
    if s['local']:
        c=r['certificate'];check(p/'checkpoint',c,1,pid)
        s.update(freq_cm1=c['frequencies_cm1'],E=c['E'],gradient=c['gradient_norm'])
        gas=ref.get('cis' if name in ('cis','cis_evd') else 'NH3_integrated' if name in ['opt','NH3','freq','irc','NH3_974'] else '')
        if gas:
            s.update(dE_TS_Eh=c['E']-float(gas['E_TS_Eh']),d_imag_abs_cm1=abs(c['frequencies_cm1'][0])-abs(float(gas['imag_cm1'])))
    if 'irc' in r:
        b=r['irc'];s['path_status']=b['status']
        s['branches']=[dict(sign=t['sign'],level=t['level'],status=t['status'],n=len(t['path'])) for t in b['branches']]
        s['monitor']=r.get('audit',{}).get('status')
    if r['connected']:
        summ,points=validate('NH3_'+name if name=='irc' else name,p/'checkpoint',r)
        s['validation']=summ
        if gas:s['barrier_shift_kcal_mol']=[summ[k]-float(gas[k]) for k in ('barrier_minus','barrier_plus')]
        with (out/f'IM01W_{name}_profile.csv').open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=points[0],lineterminator='\n');w.writeheader();w.writerows(points)
    save_json(out/f'IM01W_{name}_audit.json',s)
    print(name,s['status'],s['Eg'],s.get('barrier_shift_kcal_mol'))
    return s
if __name__=='__main__':
    for name in sys.argv[1:]:audit(name)
