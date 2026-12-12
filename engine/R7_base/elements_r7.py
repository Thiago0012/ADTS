import sys,json,time
from pathlib import Path
ROOT=Path(__file__).resolve().parent;sys.path.insert(0,str(ROOT.parent/'ADTS_Motor_Integrado_v0.18'/'ADTS_Motor_Independente_v0.17'))
from engine_r7 import scf
from resources_r7 import Resources
from basis_r7 import BASES
import numpy as np
r=Resources(1000,ROOT/'scratch',256);out={}
for el,m in [('Li',2),('Be',1),('B',2),('Ne',1),('Mg',1),('P',4),('S',3),('Ar',1)]:
 try:o=scf([el],np.zeros((1,3)),0,m,'sto-3g','hf',res=r);out[el]=o
 except Exception as e:out[el]=dict(error=str(e))
 print(el,out[el].get('E',out[el].get('error')),flush=True);Path('elements_r7.json').write_text(json.dumps(out,indent=2))
