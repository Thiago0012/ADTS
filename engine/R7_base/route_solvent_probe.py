"""Fixed reference geometry diagnostic: R6 fast s/p integrals + R7 blocked cavity, R5 PBE0 SCF.
Not production backend nor independent TS discovery. Two geometries at same basis/grid/solvent.
"""
import sys,json,time
from pathlib import Path
ROOT=Path(__file__).resolve().parent;R6=ROOT.parent/'ADTS_Motor_Integrado_v0.18';sys.path[:0]=[str(R6),str(R6/'ADTS_Motor_Independente_v0.17')]
import numpy as np
from fast_eri import install
from engine_r5 import scf
import smooth_solvent_r4 as sm
from solvent_r7 import BlockField
from resources_r7 import Resources
r=Resources(1500,ROOT/'scratch',256);orig=sm.SmoothField;old=install();rows=json.load(open(R6/'inputs.json'));results=json.loads(Path('route_solvent_probe.json').read_text()) if Path('route_solvent_probe.json').exists() else {}
def field(els,x,b,z,eps,n):return BlockField(els,x,b,z,eps,n,r,'dense')
sm.SmoothField=field
for name in ['C_TS2_R','C_TS2_T','P14_TS2_R','P14_TS2_T']:
 if name in results and 'E' in results[name]:continue
 a=next(v for v in rows if v['name']==name);t=time.monotonic();x=np.array(a['x'])
 try:
  out,details=scf(a['el'],x,-1,1,'sto-3g','pbe0',grid=(24,10,20),eri='dense',dielectric=78.4,surface_n=200,details=True);details['field'].close();results[name]=dict(out,seconds=time.monotonic()-t)
 except Exception as e:results[name]=dict(error=str(e),seconds=time.monotonic()-t)
 Path('route_solvent_probe.json').write_text(json.dumps(results,indent=2));print(name,results[name].get('E'),results[name].get('error'),results[name]['seconds'],flush=True)
