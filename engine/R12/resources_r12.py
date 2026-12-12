"""Resource checks for live work arrays; disk-backed factors are evictable, not free RAM."""
import shutil
from resources_r7 import Resources,available
class JobResources(Resources):
    def __init__(self,memory_mib,scratch,block,report=None):
        super().__init__(memory_mib,scratch,block)
        self.requested=self.limit;self.limit=min(self.limit,int(.8*available()));self.reporter=report
        if self.limit<=0:raise MemoryError('No memory headroom')
    def emit(self,stage,**kw):
        if self.reporter:self.reporter(stage,**kw)
    def disk(self,n):
        super().disk(n)
        self.emit('DISK_CHECK',bytes=int(n),free=shutil.disk_usage(self.scratch).free)
