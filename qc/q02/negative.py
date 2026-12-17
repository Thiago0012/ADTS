from silicon import *
from jobs import inp
import fcntl
if __name__=='__main__':
    assert total()+19<=3500
    p=job('G5/SCF',inp('NH3',task='CONNECT',budget=5).replace(' chol_tol',' maxiter 1\n chol_tol'))
    q=job('G5/budget',inp('NH3',task='CONNECT',budget=3))
    d=job('G5/lock',inp('H2',budget=11))
    with open(d/'run.adts/.adts_work/run/RUN.lock') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        job('G5/lock',inp('H2',budget=11),resume='locked_')
    assert read(d/'locked_resume.json')['exit_code']==2
    assert all(read(t/'run.json')['exit_code']!=0 for t in (p,q))
    assert all(result(t)['status']!='empirical_irc_agreement' for t in (p,q))
