"""Recompute metrics from the immutable native records, no fitted tolerances."""
from pathlib import Path
import csv,sys,json,hashlib
import numpy as np
from scipy.spatial.transform import Rotation

HERE = Path(__file__).resolve().parent
Q=Rotation.from_rotvec(np.deg2rad(37)*np.array([1.,2.,3.])/np.sqrt(14)).as_matrix()


def read(p):
    return json.loads(p.read_text())


def maxatom(x):
    return float(np.linalg.norm(x,axis=1).max())


def table(p,rows):
    with p.open('w',newline='') as f:
        writer=csv.DictWriter(f,list(dict.fromkeys(k for r in rows for k in r)),lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def checkpoint(f):
    a=read(f)
    assert a.pop('checksum')==hashlib.sha256(json.dumps(a,sort_keys=True,default=str).encode()).hexdigest()
    return a


def collect(folder,version):
    rows=[]
    directional=[]
    paths=sorted(folder.glob('*__orig/data.json'))+sorted(f for f in folder.glob('*/data.json') if '__orig' not in f.parent.name)
    ref={}
    for p in paths:
        d=read(p)
        k=d['case']
        mode=d['mode']
        a=d['results']
        assert d['calls']==len(a) and d['reused']==0
        b=a[0] if mode=='fd' else a[-1]
        if mode=='orig':
            ref[k]=b
        chk=[checkpoint(f) for f in (p.parent/'work/checkpoint').glob('*.json')]
        assert len(chk)==len(a)+sum('g' in r for r in a)
        assert all(t['protocol']==d['pid'] for t in chk)
        gerr=[];errs=[];net=[];torque=[];trace=[];res=[];surf=[];ranks=[];iters=[]
        for r in a:
            ck,=[t for t in chk if t['x']==r['x'] and ('g' in t)==('g' in r)]
            e=ck['electronic']
            assert ck['E']==r['E']==e['E']
            res.append(e['residual'])
            trace.append(abs(e['density_trace']-e['electrons']))
            ranks.append(e['eri_meta']['rank'])
            iters.append(e['iterations'])
            if e['solvent_meta']:
                assert e['solvent_meta']['model']=='ADTS-SOLV-Water-SC01'
                surf.append(e['solvent_meta']['surface_residual'])
            errs.append(abs(e['energy_ledger']['closure_error']))
            if 'g' in r:
                assert r['g']==ck['g']
                g=np.array(r['g'])
                x=np.array(r['x'])
                net.append(np.linalg.norm(g.sum(0)))
                torque.append(np.linalg.norm(np.cross(x-x.mean(0),g).sum(0)))
                parts=e['gradient_components']
                gerr.append(abs(g-sum(np.array(t) for t in parts.values())).max())
                if e.get('solvent_gradient_components'):
                    gerr.append(abs(np.array(parts['solvent'])-sum(np.array(t) for t in e['solvent_gradient_components'].values())).max())
        row=dict(case=k,version=version,method=d['method'],basis=d['basis'],grid=d['grid'] if surf else None,
                 test=mode,E_Eh=b['E'],dE_abs_Eh=None,max_atom_dg_Eh_bohr=None,FD_Eh_bohr=None,
                 residual=max(res),trace_error_e=max(trace),surface_residual=max(surf,default=None),
                 closure_Eh=max(errs),g_closure_Eh_bohr=max(gerr,default=None),
                 net_Eh_bohr=max(net,default=None),torque_Eh=max(torque,default=None),
                 RSS_KiB=max(r['RSS_KiB'] for r in a),wall_s=sum(r['wall_s'] for r in a),
                 SCF_calls=len(a),max_SCF_iter=max(iters),min_rank=min(ranks),max_rank=max(ranks),
                 status='PASS',evidence=p.parent.name)
        ok=max(res)<=1.00001e-8 and max(trace)<=1e-6 and max(errs)<=1e-10 and max(gerr,default=0)<=1e-10
        target=ref[k]
        if mode!='orig':
            order=np.argsort(d['order'])
            row['dE_abs_Eh']=abs(b['E']-target['E'])
            if mode=='fd':
                x=np.array(target['x'])
                assert np.array_equal(x,b['x']) and len(a)==9
                errors=[]
                for m,l in zip(a[1::2],a[2::2]):
                    j,h,_=m['label'].split('_')
                    h=float(h)
                    v=(np.array(l['x'])-m['x'])/(2*h)
                    assert abs(np.linalg.norm(v)-1)<1e-10
                    assert np.max(abs((np.array(l['x'])+m['x'])/2-x))<1e-13
                    fd=(l['E']-m['E'])/(2*h)
                    analytic=np.sum(np.array(target['g'])*v)
                    errors.append(abs(analytic-fd))
                    directional.append(dict(case=k,direction=j,h=h,Eplus=l['E'],Eminus=m['E'],
                                            fd=fd,analytic=analytic,abs_error=errors[-1]))
                row['FD_Eh_bohr']=max(errors)
                ok &= max(errors)<=1e-6 and row['dE_abs_Eh']<=1e-9
            else:
                q=Q if mode=='rot' else np.eye(3)
                t=np.arange(1,4) if mode=='rot' else 0
                assert maxatom(np.array(b['x'])[order]-(np.array(target['x'])@q.T+t))<1e-12
                row['max_atom_dg_Eh_bohr']=maxatom(np.array(b['g'])[order]-np.array(target['g'])@q.T)
                ok &= row['dE_abs_Eh']<=2e-6 and row['max_atom_dg_Eh_bohr']<=1e-5
        if not ok:row['status']='FAIL'
        rows.append(row)
    grids=[]
    for mol in ('H2O_HF','Si_HF','Si_B_HF'):
        a,b=[ref[mol+'_'+str(n)] for n in (590,974)]
        assert a['x']==b['x']
        dg=maxatom(np.array(a['g'])-b['g'])
        grids.append(dict(case=mol,version=version,n1=590,n2=974,delta_E_Eh=b['E']-a['E'],
                          max_atom_dg_Eh_bohr=dg,status='PASS' if dg<=1e-5 else 'FAIL'))
    return rows,directional,grids
