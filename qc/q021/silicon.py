"""HF_TS2 controlled alternatives. Frozen Q02c prefix is model-only."""
from laboratory import *

def silicon(variant):
    a=read(raw/'G3/diagnosis.json')
    x=np.array(a['x']);Q=np.array(a['Q']);B=np.array(a['B'])
    hist=a['records'][0]
    def action(d,s,y):
        assert np.array_equal(x,y) and np.array_equal(a['m'],s.m)
        assert np.array_equal(chart(y,s.m).Q,Q)
        e,g=s.eg(y)
        d.update(reproduction=dict(old=a['protocol'],new=s.pid,dE=e-hist['E'],dg=norm(g-hist['g'])))
        if abs(e-hist['E'])>1.e-7 or norm(g-hist['g'])>1.e-6:raise ValueError('unmatched PES')
        if variant=='probe':
            w,V=np.linalg.eigh(B);rows=[]
            for v,lam in zip(V.T[:2],w):
                for h in (.003,.0015):
                    ee=[s.eg(x+t*(Q@v).reshape(x.shape)) for t in (h,-h)]
                    f,b=ee
                    H=Q.T@(f[1]-b[1]).ravel()/(2*h)
                    rows.append(dict(lam=lam,step=h,rayleigh=v@H,ritz=norm(H-v*lam),
                        energy_curvature=(f[0]+b[0]-2*e)/h**2,slope_error=(f[0]-b[0])/(2*h)-np.sum(g.ravel()*(Q@v))))
            d.update(probes=rows,status='model_check',consistent=all(np.sign(r['lam'])==np.sign(r['rayleigh'])
                 and r['ritz']<.1*abs(r['lam']) for r in rows))
        else:
            probe=read(raw/'G3/probe/data.json')
            if not probe.get('consistent'):raise ValueError('unresolved prior')
            if variant=='C':
                from curved import curved
                curved(s,y,B,s.native.els,d,reserve=92)
            else:recover(s,y,s.native.els,B,variant,reserve=92,audit=d)
    past=['probe','A','AB','C']
    return run('G3/'+variant,(old/'G4/history/replay.inp').read_text(),
        Policy(radius=.08,min_pair_bohr=.35,maxiter=60),dict(probe=9,A=180,AB=180,C=220)[variant],
        action,[raw/f'G3/{t}/checkpoint' for t in past[:past.index(variant)]],prefix=0 if variant=='probe' else 45)
if __name__=='__main__':silicon(sys.argv[1])
