"""Candidate launcher; all molecular tasks share the R30 driver."""
import run_r30 as base
from oracle_r312 import Oracle
import signal,sys

class Report(base.Report):
    def line(self,s):
        return super().line(s.replace('Version 0.39 | R27-CANDIDATE | Development build','Version 0.27-rc1-r312 | R31.2-ERI | Experimental release candidate'))
    def event(self,stage,**kw):
        if stage in ('ADTS_VERSION','RESUMED_SESSION'):kw['version']='0.27-rc1-r312'
        # bypass base Report override of ADTS_VERSION
        return base.CandidateReport.event(self,stage,**kw)

if __name__=='__main__':
    def stop(sig,frame):raise KeyboardInterrupt(f'signal {sig}')
    signal.signal(signal.SIGTERM,stop)
    try:sys.exit(base.main(Oracle,Report,'0.27-rc1-r312','R31.2 experimental ERI; internal 0.41'))
    except (ValueError,OSError,KeyError,RuntimeError,MemoryError,IndexError,TypeError) as e:
        print('ADTS INPUT/EXECUTION ERROR ['+base.diagnostic(str(e))[0]+']: '+str(e)+'\n'+base.diagnostic(str(e))[1],file=sys.stderr);sys.exit(2)
