"""S0. Fixed physical coordinates. A separate SC01 gauge, with its full pullback."""
from points import *
from frame_sc01 import CubicFrame
from basis_r7 import basis

def cases(case):
    if case in ('NH3','trans','cis'):
        path={'NH3':'water','cis':'cis','trans':'peroxide/seed_00'}[case]
        d=json.loads((work/'suite'/path/'result.json').read_text())
        return read(case)[0],np.asarray(d['certificate']['geometry_bohr']),0
    e,x,q=read(case)
    return e,x,q

def run():
    out={}
    folder=work/'solv/S0'
    for case in ['HCN','HNC','AlOH','HAlO','SiOAl','SiOAl_anion','trans','NH3','cis','H2O']:
        e,x,q=cases(case)
        try:
            f=CubicFrame.choose(e,x)
            y,_=f.evaluate(x)
        except ValueError as err:
            out[case]=dict(status='OUT_OF_SCOPE',error=str(err),x=x)
            continue
        if case not in ('NH3','cis','H2O'):
            out[case]=dict(status='INCONCLUSIVE',note='chart constructed, no E/g',x=x)
            continue
        rows=out[case]=[]
        for n in [350,590,974]:
            r=point(folder,case+'_'+str(n),e,y,dict(aqueous,surface_n=n,charge=q))
            if 'error' in r:
                rows.append(dict(n=n,error=r['error']));continue
            g=f.pullback(x,np.array(r['g']))
            rows.append(dict(n=n,E=r['out']['E'],g=g,pol=r['out']['solvation_electrostatic'],
                             norm=norm(g),x=x,elapsed=r['elapsed'],peak=r['peak_KiB']))
        dump(here/'results/S0_SC01.json',out)
if __name__=='__main__':run()
