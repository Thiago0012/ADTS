from solv_native import *
def series(case):
    e,x,q=cases(case)
    folder=raw/'S2'
    d=dict(case=case,elements=e,q=q,x=x,samples=[])
    revision=case in ('H2O','cis','trans','NH3','SiH2O')
    target=out/(('S2v2_' if revision else 'S2_')+case+'.json')
    res=native.driver.JobResources(1500,work,128)
    for n in [350,590,974]:
        key=case+'_'+str(n)
        a=dict(n=n)
        d['samples'].append(a)
        try:
            charts,_,size=plan(e,x,basis(tuple(e),'sto-3g'),n,res)
        except (MemoryError,ValueError) as error:
            a.update(status='INCONCLUSIVE' if isinstance(error,MemoryError) else 'OUT_OF_SCOPE',error=str(error))
        else:
            a.update(estimate=size,count=len(charts))
            prior=raw/'S1'/(key+'.json')
            location=prior.parent if prior.exists() else folder
            if revision and n!=350:location=raw/'S2v2'
            r=point(location,key,e,x,cfg(q,n))
            assert r['settings']['surface_n']==n
            if 'out' in r:
                v=r['out']
                assert v['solvent_meta']['surface_points']==n*len(e)
                a.update(status='PASS',E=v['E'],g=r['g'],gnorm=norm(r['g']),residual=v['residual'],
                         cycles=v['iterations'],polarization=v['solvation_electrostatic'],scf_s=r['scf_s'],
                         elapsed=r['elapsed'],peak=r['peak_KiB'],meta=v['solvent_meta'],id=r['id'],reuse=prior.exists())
            else:a.update(status='FAIL',error=r['error'])
        dump(target,d)
    # Approach to the linear exclusions, no stationary classification.
    if case in ('HCN','HNC','HAlO','AlOH'):
        y=x.copy()
        y[-1,1]=.5
        r=point(folder,case+'_bent',e,y,cfg(q))
        d['bent']=dict(x=y,energy=r.get('out',{}).get('E'),error=r.get('error'))
        dump(target,d)
    print(case,[a['status'] for a in d['samples']],flush=True)
    if os.getenv('LAB') and (Path(os.environ['LAB'])/'send').exists():
        import subprocess
        subprocess.run(['bash',os.environ['LAB']+'/send',str(target)],check=True)
if __name__=='__main__':
    for key in sys.argv[1:]:series(key)
