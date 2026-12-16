"""R31.3 experimental launcher, preserving the original R30 nuclear driver."""
import run_r30 as base
from run_r312 import Report as PreviousReport
from oracle_r313 import Oracle
import signal,sys

class Report(PreviousReport):
    def line(self,s):
        return base.Report.line(self,s.replace('Version 0.39 | R27-CANDIDATE | Development build','Version 0.27-rc1-r313 | R31.3-SOLV | Experimental candidate'))
    def event(self,stage,**kw):
        if stage in ('ADTS_VERSION','RESUMED_SESSION'):kw['version']='0.27-rc1-r313'
        return base.CandidateReport.event(self,stage,**kw)

if __name__=='__main__':
    def stop(sig,frame):raise KeyboardInterrupt(f'signal {sig}')
    signal.signal(signal.SIGTERM,stop)
    try:sys.exit(base.main(Oracle,Report,'0.27-rc1-r313','R31.3 experimental Water molecular frame; internal 0.41'))
    except (ValueError,OSError,KeyError,RuntimeError,MemoryError,IndexError,TypeError) as e:
        print('ADTS INPUT/EXECUTION ERROR ['+base.diagnostic(str(e))[0]+']: '+str(e)+'\n'+base.diagnostic(str(e))[1],file=sys.stderr);sys.exit(2)
