"""R31.4 explicit experimental launcher, generated driver installed separately."""
import sys, signal
import run_r314_driver as driver
from run_sc01 import Oracle, Report as SC01Report
from report_r27 import Report as NativeReport
VERSION='0.27-rc1-r314-p01'
class Report(SC01Report):
    def line(self,s):
        return NativeReport.line(self,s.replace('Version 0.39 | R27-CANDIDATE | Development build','Version '+VERSION+' | Experimental integrated nuclear workflow'))
    def event(self,stage,**kw):
        if stage in ('ADTS_VERSION','RESUMED_SESSION'):kw['version']=VERSION
        return NativeReport.event(self,stage,**kw)
if __name__=='__main__':
    def stop(sig,frame):raise KeyboardInterrupt(f'signal {sig}')
    signal.signal(signal.SIGTERM,stop)
    try:sys.exit(driver.main(Oracle,Report,VERSION,'R31.4 P01; SC01 gas/water; empirical nuclear workflow'))
    except (ValueError,OSError,KeyError,RuntimeError,MemoryError,IndexError,TypeError) as e:
        print('ADTS R31.4 INPUT/EXECUTION ERROR: '+str(e),file=sys.stderr);sys.exit(2)
