"""R30 validation/cache contract with explicit candidate backend identity."""
from oracle_r30 import Oracle as Base
from search_r9 import ident
from memory_r18 import PersistentMemory

class Oracle(Base):
    def __init__(self,els,settings,root,budget,report):
        cfg=dict(settings)
        if cfg['method']!='lc-lda-pbec':cfg['eri_backend']='r312'
        super().__init__(els,cfg,root,budget,report)
        self.pid=ident(dict(parent=self.pid,backend='r312_boys_scratch_v1'))
        self.orbitals=PersistentMemory(self.root/'orbitals',self.pid)
