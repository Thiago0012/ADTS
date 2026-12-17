from reference import *
from baseline import compare
import fcntl,shutil

def load(p):return json.loads(p.read_text())
def coords(s,x):
    rows=s.split('* xyz')[1].splitlines()
    return s.split('* xyz')[0]+'* xyz'+rows[0]+'\n'+''.join(row.split()[0]+' '+' '.join(f'{v:.16g}' for v in z)+'\n' for row,z in zip(rows[1:],x*.529177210903))+'*\n'

def restart():
    p=job('negative/disk',inp('H2'))
    d=p/'run.adts'
    shutil.copytree(d,p/'original')
    job('negative/disk',inp('H2'),resume='same_')
    assert load(d/'run.summary.json')['new_evaluations']==0
    with open(d/'.adts_work/run/RUN.lock') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        job('negative/disk',inp('H2'),resume='locked_')
    f=p/'run.inp'
    try:
        f.write_text(inp('H2',h=.002))
        job('negative/disk',f.read_text(),resume='changed_')
    finally:f.write_text(inp('H2'))

if __name__=='__main__':
    for name in ('H2','NH3','W'):
        for task in ('SP','ENGRAD'):job('G0/'+name+'_'+task+'_Q01',inp(name,task))
    compare('Q01')
    for f in ('budget','failed'):job('negative/'+f,(raw/'P01'/f/'run.inp').read_text())
    restart()
    files={n:inp(n) for n in ('H2','NH3','TS','W')}
    files['WT']=(raw/'G0/WT_stability/run.inp').read_text().replace('ENGRAD SCFStability','FREQ')
    opt=raw/'P01/DFTopt'
    files['DFT']=coords((opt/'run.inp').read_text().replace(' OPT ',' FREQ '),np.array(load(opt/'run.adts/run.results/r314/result.json')['x']))
    for name,s in files.items():
        p=job('Q01/'+name,s)
        if name in ('DFT','WT') and not load(p/'run.json')['exit_code']:
            examine(name,s,reference)
    for name in ['NH3','TS','W','DFT']:
        x=np.array(load(raw/f'Q01/{name}/run.adts/run.summary.json')['geometry_bohr'])
        job('map/'+name,coords(files[name],x[P[len(x)]]@rot.T+[1.,2.,3.]))
    examine('xcTight',files['DFT'].replace('GridLebedev','GridLebedevTight'),noise)
    for n in ('Si','SN2'):
        job('negative/'+n,(raw/f'ref/{n}/ref.inp').read_text().replace('ENGRAD','FREQ'))
