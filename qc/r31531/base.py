from pathlib import Path
import sys,os,time,json,ast,hashlib,csv
import numpy as np
from numpy.linalg import norm
here=Path(__file__).resolve().parent
root=here.parents[1];res=here/'results';raw=Path(os.environ['FAST'])/'raw'
raw.mkdir(exist_ok=True,parents=True)
sys.path[:0]=[str(root/n) for n in ('engine/R12','research/im01','research/q021','research/r3153','research/r31531')]
from optts_r314 import Oracle,Settings,refine,full_hessian,BudgetExhausted,fixed_certificate
from integrated_r314 import save_json
from refinement import solve,State,fit
from advanced import local
from optts_metric_r314 import search
def read(p):return json.loads(Path(p).read_text())
def table(name,rows):
    with (res/name).open('w') as f:
        w=csv.DictWriter(f,list(dict.fromkeys(k for d in rows for k in d)),lineterminator='\n')
        w.writeheader();w.writerows(rows)
