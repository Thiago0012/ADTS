from jobs import *
def compare(tag):
    rows=[]
    for name in ('H2','NH3','W'):
        for task in ('SP','ENGRAD'):
            dirs=[raw/'G0'/f'{name}_{task}_{v}'/'run.adts' for v in ['SC01',tag]]
            a,b=[json.loads((p/'run.summary.json').read_text()) for p in dirs]
            diff=a['E']-b['E']
            dg=np.linalg.norm(np.loadtxt(dirs[0]/'run.grad')-np.loadtxt(dirs[1]/'run.grad')) if task=='ENGRAD' else None
            rows.append(dict(name=name,task=task,E=b['E'],dE=diff,dg=dg))
            assert abs(diff)<1e-11 and (dg is None or dg<1e-10)
    (raw/'G0'/f'{tag}.json').write_text(json.dumps(rows,indent=2))
if __name__=='__main__':
    compare('P01')
    for name in ['H2','NH3','TS','W']:
        if name=='TS':job('G0/TS_stability',inp('TS','ENGRAD','SCFStability'))
        for tag in ('R22','P01'):
            job(tag+'/'+name,inp(name),tag=='R22')
    job('P01/failed',inp('NH3').replace(' chol_tol',' maxiter 1\n chol_tol'))
    job('P01/budget',inp('NH3',budget=3))
    job('P01/DFTopt',(here.parent/'sc01/inputs/H2O_PBE_590.inp').read_text().replace('ENGRAD','OPT').replace(' ADTS-SOLV(Water-GC2)','').replace(' block',' budget 90\n block'))
