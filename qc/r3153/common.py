from pathlib import Path
import sys,os,json,hashlib,time,resource
import numpy as np
from numpy.linalg import norm
here=Path(__file__).resolve().parent
root=here.parents[1]
raw=Path(os.environ['FAST'])/'raw'
out=here/'results'
sys.path[:0]=[str(root/d) for d in ['engine/R12','research/im01','research/q021','research/r3153']]
from run import native
from integrated_r314 import save_json,jsonable
from optts_r314 import Oracle,refine,Settings,BudgetExhausted,full_hessian,bofill,spectral_step
from advanced import local,multisecant
def read(p):return json.loads(Path(p).read_text())
