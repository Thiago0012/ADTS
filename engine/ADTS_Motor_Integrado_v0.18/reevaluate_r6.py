"""Reevaluate selected geometries using the original v0.17 SCF implementation.
No automatic TS certification, no energy mixing across methods. Atomic checkpoint output.
"""
import argparse,json,time,hashlib,os,sys
from pathlib import Path
os.environ.setdefault('OPENBLAS_NUM_THREADS','1');os.environ.setdefault('NUMBA_NUM_THREADS','4')
D=Path(__file__).resolve().parent;sys.path.insert(0,str(D/'ADTS_Motor_Independente_v0.17'))
from discovery_r6 import read_xyz
from engine_r5 import scf

def main():
 p=argparse.ArgumentParser();p.add_argument('geometries',nargs='+');p.add_argument('--charge',type=int,required=True);p.add_argument('--multiplicity',type=int,required=True);p.add_argument('--basis',required=True);p.add_argument('--method',default='pbe0');p.add_argument('--grid',nargs=3,type=int,default=[45,14,28]);p.add_argument('--dielectric',type=float);p.add_argument('--surface-n',type=int,default=74);p.add_argument('--eri',choices=['dense','chol'],default='chol');p.add_argument('--out',required=True);a=p.parse_args();path=Path(a.out);cfg=dict(charge=a.charge,multiplicity=a.multiplicity,basis=a.basis,method=a.method,grid=a.grid,dielectric=a.dielectric,surface_n=a.surface_n,eri=a.eri,engine='v0.17 original');result=dict(protocol=cfg,records=[])
 if path.exists():
  result=json.loads(path.read_text());assert result['protocol']==cfg,'Protocol changed; use different output'
 for f in a.geometries:
  f=Path(f);sha=hashlib.sha256(f.read_bytes()).hexdigest();key=(str(f),sha)
  if any((r['file'],r['sha256'])==key and 'E'in r for r in result['records']):continue
  el,x=read_xyz(f);t=time.monotonic();r=dict(file=str(f),sha256=sha,status='not_certified')
  try:r.update(scf(el,x,a.charge,a.multiplicity,a.basis,a.method,grid=tuple(a.grid),dielectric=a.dielectric,surface_n=a.surface_n,eri=a.eri,unrestricted=(a.multiplicity!=1 and a.method in ('pbe','pbe0','lc-lda-pbec'))))
  except Exception as ex:r['error']=repr(ex)
  r['seconds']=time.monotonic()-t;result['records'].append(r);temp=path.with_suffix('.tmp');temp.write_text(json.dumps(result,indent=2));temp.replace(path);print(str(f),r.get('E'),r.get('error'),r['seconds'],flush=True)
if __name__=='__main__':main()
