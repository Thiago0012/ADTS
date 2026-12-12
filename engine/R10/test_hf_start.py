import bootstrap_r10
from hf_gradient import gradient
from input_r7 import read_xyz
from pathlib import Path
import time,numpy as np
p=Path(__file__).parent.parent/'R9/NH3_R.xyz';e,x=read_xyz(p)
for i in range(3):
 t=time.time();r,g=gradient(e,x,0,1,'sto-3g');print(i,r['E'],np.linalg.norm(g),time.time()-t,flush=True)
