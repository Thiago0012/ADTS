"""Produce selected gates, machine readable tables and raw evidence references."""
from measure import *
from collections import Counter
import statistics


def summarize(root, dest):
    dest.mkdir(parents=True,exist_ok=True)
    rows,fd,grids=collect(root/'native','SC01')
    trials=[]
    for version in ['pilot','fixed']:
        if (root/version/'native').exists():
            r,_,g=collect(root/version/'native',version)
            trials.extend(r)
            grids.extend(g)
    math=read(root/'mathematics.json')
    gates={}
    def check(name,x,limit,evidence):
        gates[name]=dict(status='PASS' if x<=limit else 'FAIL',measured=float(x),
                         upper_bound=limit,evidence=evidence)

    def peak(items,key):
        return max(r[key] for r in items if r[key] is not None)

    def target(k):
        return read(root/'native'/(k+'__orig/data.json'))['results'][0]

    def change(a,b):
        t,u=target(a),target(b)
        assert t['x']==u['x']
        return u['E']-t['E'],maxatom(np.asarray(t['g'])-u['g'])

    result='SC01_RESULTS.csv'
    for mode,count in [('perm',5),('rot',5),('path',2)]:
        selected=[r for r in rows if r['test']==mode]
        assert len(selected)>=count
        check(mode+'_E_Eh',peak(selected,'dE_abs_Eh'),2e-6,result)
        check(mode+'_g_Eh_bohr',peak(selected,'max_atom_dg_Eh_bohr'),1e-5,result)
    assert len(fd)==20
    check('FD_Eh_bohr',peak(fd,'abs_error'),1e-6,'directional.csv')
    check('SP_ENGRAD_Eh',peak([r for r in rows if r['test']=='fd'],'dE_abs_Eh'),1e-9,result)
    for name,tol in [('trace_error_e',1e-6),('residual',1.00001e-8),('g_closure_Eh_bohr',1e-10),
                     ('closure_Eh',1e-10)]:
        check(name,peak(rows,name),tol,result)
    for mol in ('H2O_PBE','H2O_PBE_XC65'):
        e,g=change(mol+'_590',mol+'_974')
        grids.append(dict(case=mol,version='SC01',n1=590,n2=974,delta_E_Eh=e,
                          max_atom_dg_Eh_bohr=g,status='PASS' if g<=1e-5 else 'FAIL'))
    high=[r for r in grids if r['version']=='SC01']
    check('surface_max_dg_Eh_bohr',peak(high,'max_atom_dg_Eh_bohr'),1e-5,'grids.csv')
    grid_dE={r['case']:r['delta_E_Eh'] for r in high}
    check('relative_B_minus_A_kcal_mol',abs(grid_dE['Si_B_HF']-grid_dE['Si_HF'])*627.509474,.1,'grids.csv')
    xc={}
    for n in ('590','974'):
        e,g=change('H2O_PBE_'+n,'H2O_PBE_XC65_'+n)
        xc[n]=dict(dE_Eh=e,dg_Eh_bohr=g)
    check('fixed_density_dE_dD',math['field']['fock_error'],1e-8,'mathematics.json')
    check('fixed_density_dE_dx',abs(np.array(math['field']['analytic'])-math['field']['fd']).max(),
          1e-7,'mathematics.json')
    check('sphere_Born_Eh',max(abs(t['E']-t['exact']) for t in math['sphere'] if t['t']==0),
          1e-12,'mathematics.json')
    check('gas_Si_Eh',abs(target('Si_gas_A')['E']+583.368328094474),1e-9,'SC01_RESULTS.csv')
    assert (root/'native/H2O_HF_590__orig/resume_ok').is_file()
    gates['resume']=dict(status='PASS',evidence='H2O_HF_590__orig/resume_ok')
    stats={}
    if (root/'bench/cost.json').exists():
        perf=read(root/'bench/cost.json')
        for version in ['r312','SC01']:
            series=[r for r in perf if r['version']==version and r['repeat']]
            assert len(series)==3
            v=[r['elapsed'] for r in series]
            stats[version]=dict(times_s=v,median_s=statistics.median(v),sample_sd_s=statistics.stdev(v),
                                peak_process_KiB=max(t['RSS_KiB'] for t in series))
            for t in series:
                assert abs(t['E']-series[0]['E'])<1e-9 and maxatom(np.asarray(t['g'])-series[0]['g'])<1e-8
        check('warm_wall_ratio_Si_974',stats['SC01']['median_s']/stats['r312']['median_s'],1.20,'cost.json')
    else:
        gates['warm_wall_ratio_Si_974']=dict(status='NOT_RUN')
    water=[r for r in rows if r['grid'] is not None]
    opt=root/'opt/NH3_OPT.summary.json'
    if opt.exists():
        d=read(opt)
        c=d.get('optimization',{}).get('classification',{})
        passed=(d['status']=='minimum_nuclear' and c.get('index')==0 and c.get('near_zero')==0 and
                c.get('gradient_norm',1.)<=1e-5 and len(c.get('frequencies_cm1',[]))==6)
        if passed:
            hq=np.loadtxt(opt.parent/'NH3_OPT.hess')
            H,T=hq[:6],hq[6:]
            masses=np.repeat(d['masses_amu'],3)
            assert H.shape==(6,6) and T.shape==(12,6)
            assert abs(T.T@(masses[:,None]*T)-np.eye(6)).max()<1.e-10
            freq=np.sqrt(np.linalg.eigvalsh(H))*5140.487
            assert abs(freq-np.loadtxt(opt.parent/'NH3_OPT.freq')).max()<1.e-6
            modes=np.array(read(opt.parent/'NH3_OPT.modes.json')['modes_cartesian_bohr_per_sqrt_amu']).reshape(6,12)
            v=T.T@(masses[:,None]*modes.T)
            assert abs(H@v-v*(freq/5140.487)**2).max()<1.e-10
            assert abs(v.T@v-np.eye(6)).max()<1.e-10
        gates['NH3_OPT']=dict(status='PASS' if passed else 'FAIL',evidence=opt.name,engine_status=d['status'],
              gradient_norm=c.get('gradient_norm'),frequencies_cm1=c.get('frequencies_cm1'),
              audits=c.get('hessian_audits'),calls=d.get('new_evaluations'))
    else:gates['NH3_OPT']=dict(status='NOT_RUN')
    for k in ('TS_connectivity','nonpolar','experimental_hydration','general_compositions','linear'):
        gates[k]=dict(status='OUT_OF_SCOPE')
    # A deliberately severe physical probe, separate from numerical tolerances.
    stress=math['sphere'][-1]
    assert stress['t']==.85
    summary=dict(sphere_boundary_probe=dict(n=stress['n'],offset_fraction=stress['t'],
            error_kcal_mol=(stress['E']-stress['exact'])*627.509474,
            gradient_error_Eh_bohr=stress['g']-stress['g_exact'],scope='diagnostic only'),
        aqueous_peak_net=peak(water,'net_Eh_bohr'),aqueous_peak_torque=peak(water,'torque_Eh'),
        profile='SC01 experimental',gates=gates,grid_XC_75_41_to_100_65=xc,
        runs=len(rows),SCF_calls=sum(r['SCF_calls'] for r in rows),
        peak_net=peak(rows,'net_Eh_bohr'),peak_torque=peak(rows,'torque_Eh'),
        peak_surface_residual=peak(rows,'surface_residual'),cost=stats)
    table(dest/result,rows)
    if trials:table(dest/'pilots.csv',trials)
    table(dest/'directional.csv',fd)
    table(dest/'grids.csv',grids)
    (dest/'SC01_GATES.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
    print('gates', Counter(t['status'] for t in gates.values()))
    print('failed',[k for k,t in gates.items() if t['status']=='FAIL'])
    if any(t['status']=='FAIL' for t in gates.values()):return 2
    return 0


if __name__=='__main__':
    sys.exit(summarize(Path(sys.argv[1]),Path(sys.argv[2])))
