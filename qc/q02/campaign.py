"""Native jobs use Q01's runner. Freeze seeds before consulting outcomes."""
import os,sys,json,hashlib,zipfile,shutil
from pathlib import Path
import numpy as np
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'q01'))
from jobs import raw,job,native
from scipy.spatial.transform import Rotation
lab=raw.parent
def read(f):return json.loads(f.read_text())
def sha(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def cert(n):return read(here.parent/'q01/results/certificates'/f'Q01_{n}_classification.json')
def seed(n):return (here/f'inputs/{n}.inp').read_text()
def coords(s,x):
    rows=s.split('* xyz')[1].splitlines()
    return s.split('* xyz')[0]+'* xyz'+rows[0]+'\n'+''.join(row.split()[0]+' '+' '.join(f'{v:.17g}' for v in z)+'\n' for row,z in zip(rows[1:],x*.529177210903))+'*\n'
rot=Rotation.from_rotvec(np.array([1.,2.,3.])/np.sqrt(14)*.67).as_matrix()
def mapped(x):return x[[0,2,3,1]]@rot.T+[1.,2.,3.]
def freeze():
    manifest=read(here.parent/'q01/Q01_MANIFEST.json')
    for f,m in manifest['files'].items():assert sha(here.parents[1]/f)==m['sha256'],f
    f=Path('/workspace/shared/downloads/Q01/Q01_native.zip')
    assert sha(f)==manifest['external'][f.name]['sha256']
    spec={}
    with zipfile.ZipFile(f) as z:
        for n in ['TS','WT','NH3','W']:
            s=z.read(f'Q01/{n}/run.inp').decode()
            ref=cert(n)
            assert ref==json.loads(z.read(f'Q01/{n}/run.adts/run.results/r314/final/classification.json'))
            p=here/f'inputs/{n}.inp';p.write_text(s.rstrip()+'\n')
            x=np.array(ref['geometry_bohr'])
            assert np.array_equal(x,native.driver.parse(p)['geometry'])
            if n not in ('TS','WT'):continue
            U=np.array(ref['cartesian_modes'])
            for tag,t,u in [('plus',.04,0),('minus',-.04,0),('stable',0,.04),('mix',.12,.04),('hold',-.12,.037)]:
                if n=='WT' and tag!='plus':continue
                d=(t*U[:,0]+u*U[:,3]).reshape(x.shape)
                spec[n+tag]=dict(delta=d.tolist(),mw=[t,u],modes=[0,3],holdout=tag=='hold')
                (here/f'inputs/{n+tag}.inp').write_text(coords(s,x+d))
                if tag=='plus' and n=='TS':(here/'inputs/rot.inp').write_text(coords(s,mapped(x+d)))
    (here/'inputs/spec.json').write_text(json.dumps(spec,indent=2))
def run(label,n,task,budget,extra=''):
    import re
    s=seed(n).replace('FREQ',task)
    s=re.sub(r'budget \d+',f'budget {budget}',s)
    s=s.replace('geom_maxiter 25','geom_maxiter 80\n trust_radius 0.25\n ctol 1e-6\n branch_maxiter 400'+extra)
    p=job(label,s)
    path=p/'run.adts/run.summary.json'
    if not path.exists():raise RuntimeError((p/'plan.log').read_text()[-240:])
    a=read(path)
    print(a['status'],a['new_evaluations'],a.get('error',''),flush=True)
    return p
if __name__=='__main__':
    freeze()
    run('G0/freq','TS','FREQ',45)
    run('G0/base','TS','CONNECT',400)
