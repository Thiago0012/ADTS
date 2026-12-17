import os,sys,subprocess,json,hashlib,zipfile,time,resource
from pathlib import Path
import numpy as np
from numpy.linalg import norm
root=Path(__file__).resolve().parents[2]
lab=Path(os.environ['LAB'])
raw=lab/'raw'
old=Path(os.environ['OLD'])
here=root/'qc/q021'
out=here/'results'
out.mkdir(exist_ok=True)
sys.path[:0]=[str(root/'research/q021'),str(root/'qc/q02'),str(root/'qc/q01')]
from campaign import read,sha,native,coords,cert
from integrated_r314 import Session,Policy,Quota,execute,save_json,jsonable
from freq_r314 import chart,spectrum_ok
from search_r9 import ident
from threadpoolctl import threadpool_limits
from optts_r314 import Settings,Oracle,BudgetExhausted,molecular_refine
from identity import match,align
def key(pid,x):
    return hashlib.sha256(pid.encode()+np.asarray(x,dtype='<f8').tobytes()).hexdigest()
