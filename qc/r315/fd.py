from points import *
def finite(folder,label,e,x,cfg,directions):
    center=point(folder,label,e,x,cfg)
    g=np.asarray(center['g'])
    rows=[]
    for j,d in enumerate(directions):
        d=d.reshape(x.shape)/norm(d)
        a=np.sum(g*d)
        for h in [.003,.0015,.00075]:
            f=[point(folder,f'{label}_{j}_{h}_{s}',e,x+s*h*d,cfg,eg=False) for s in [-1,1]]
            if not all('out' in z for z in f):raise RuntimeError('FD incomplete')
            b=(f[1]['out']['E']-f[0]['out']['E'])/(2*h)
            ranks=[z['out']['scf_control']['metric']['rank'] for z in [*f,center]]
            assert min(ranks)==max(ranks)
            rows.append(dict(label=label,direction=j,h=h,g=a,fd=b,delta=b-a,rank=ranks[0],
                             energy_roundoff=np.spacing(abs(center['out']['E']))/h))
    return rows
if __name__=='__main__':
    data={}
    for case,method in [('H2O','hf'),('H2O','pbe'),('NH3','pbe0'),('cis','hf'),('SiH2O_path','hf'),('SN2','hf')]:
        e,x,q=read(case)
        cfg=dict(method=method,charge=q)
        if case in ('cis','SiH2O_path'):
            x=np.asarray(json.loads((here/'inputs'/(case+'.json')).read_text())['frame_bohr'])
            cfg.update(aqueous)
        label=case+'_'+method
        directions=np.eye(x.size) if label=='H2O_hf' else np.random.default_rng(315).normal(size=(2,x.size))
        try:data[label]=finite(work/'fd',label,e,x,cfg,directions)
        except Exception:data[label]=dict(error=traceback.format_exc())
        dump(here/'results/CORE_FD.json',data)
