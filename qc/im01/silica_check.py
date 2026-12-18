from evidence import *
from input_r27 import xyz_text
def confirm():
    final={}
    for name in ['SiOH4_profile','SiOH4_center']:
        path=raw/'bridge'/name
        d=read(path/'data.json');r=d.get('result',d);c=r.get('certificate')
        row=final[name]=dict(status=d['status'],shift=d.get('shift'),logical=d['logical'])
        if not c or c.get('kind')!='index1':continue
        assert check(path/'checkpoint',c,1,d['pid'])==21
        x=np.array(c['geometry_bohr']);v=np.array(c['unstable_mode'])
        g=np.array(c['samples'][0]['g'])
        dq=np.linalg.solve(np.array(c['projected_hessian']),np.array(c['chart_Q']).T@g.ravel())
        parts=(v*v).sum(axis=1)*np.array(c['masses_u'])
        assert abs(sum(parts)-1)<1e-8
        row.update(x=x,E=c['E'],gR=norm(g),shift=norm(dq),participation=parts,
            nu=c['frequencies_cm1'],lambda0=c['eigenvalues'][0],lambda1=c['eigenvalues'][1],indicator=c['error_indicator'])
        if name.endswith('center') and d['success']:
            assert norm(dq)<=.00025
            (out/'IM01_SiOH4_TS.xyz').write_text(xyz_text(['Si']+['O','H']*4,x,'IM01 HF/STO-3G gas phase, local saddle'))
            np.savetxt(out/'IM01_SiOH4_Hmw.txt',c['projected_hessian'],header='Eh/(bohr^2 u) in chart_Q')
            save_json(out/'IM01_SiOH4_modes.json',{k:c[k] for k in ('protocol','geometry_bohr','masses_u','chart_Q','cartesian_modes','frequencies_cm1','eigenvalue_intervals','kind')})
    for tag,job in [('pilot','SiOH4_launch'),('scaled','SiOH4_scaled')]:
        path=raw/'bridge'/job
        if (path/'data.json').exists():
            d=read(path/'data.json');final[tag]=dict(status=d['status'],branches=[],curvature=d.get('curvature'),use=d.get('use'),four_launches=d.get('four_launches'))
            assert not d.get('edges')
            for b in d.get('branches',[]):
                pts=b['path'];E=[f['E'] for f in pts]
                assert all(np.diff(E)<0)
                for f in pts:assert f['E']==record(path/'checkpoint',d['pid'],f['cartesian_bohr'])['E']
                final[tag]['branches'].append(dict(sign=b['sign'],level=b['level'],arc=b['arc'],steps=b['accepted'],
                    calls=b['new_calls'],status=b['status'],dE=E[-1]-E[0]))
    save_json(out/'IM01_SiOH4.json',final)
    for key,r in final.items():print(key,r['status'],r.get('shift'),r.get('branches',[]))
if __name__=='__main__':confirm()
