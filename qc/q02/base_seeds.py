from campaign import *
from reference import examine
from r22_local_reference import local
from integrated_r314 import Session,Policy,save_json
from optts_r314 import ReducedOracle
from freq_r314 import empirical_from_oracle
def compare(r,ev,x,ch):
    class E:
        calls=0
        pid=r['protocol']
        def eg(self,z):
            self.calls+=1;e,g=ev(z);return e,g.reshape(x.shape)
    s=Session(E(),ch.masses,Policy(min_pair_bohr=.35),90)
    q=ReducedOracle(s,x,ch.Q)
    def cap(z):
        return z*min(1.,.2/max(np.linalg.norm((ch.Q@z).reshape(x.shape),axis=1).max(),1e-30))
    a=local(q.eg,np.zeros(6),'index1',gtol=1e-5/(2*np.sqrt(max(ch.masses))),maxiter=80,radius=.25,maxdist=4.,h=.003,max_modes=6,surrogate=False,step_limit=cap)
    r['search']=a
    r['certificate']=s.certify(q.unpack(a['x']))
    r['accounting']=s.accounting()
if __name__=='__main__':
    assert native.VERSION.endswith('q01')
    for n in ('TSplus','TSminus','TSstable','TSmix'):
        run('G1/base_'+n,n,'OPTTS',90)
    examine('R22mix',(raw/'G1/base_TSmix/run.inp').read_text(),compare)
