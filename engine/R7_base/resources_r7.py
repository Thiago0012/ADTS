"""Resource-aware guard. No scientific cutoffs are relaxed to fit memory."""
import os, shutil
from pathlib import Path
import numpy as np

def available():
    vals=[]
    try:
        vals.append(int(next(l.split()[1] for l in Path('/proc/meminfo').read_text().splitlines() if l.startswith('MemAvailable:')))*1024)
    except Exception: pass
    try:
        vals.append(int(Path('/sys/fs/cgroup/memory.max').read_text())-int(Path('/sys/fs/cgroup/memory.current').read_text()))
    except Exception: pass
    if 'SLURM_MEM_PER_NODE' in os.environ:
        vals.append(int(os.environ['SLURM_MEM_PER_NODE'])*1024**2)
    return max(0,min(vals)) if vals else 512*1024**2

class Resources:
    def __init__(self,memory_mib=None,scratch='.',block=128):
        self.limit=int(available()*.65) if memory_mib is None else int(memory_mib*1024**2)
        self.scratch=Path(scratch); self.scratch.mkdir(parents=True,exist_ok=True)
        self.block=int(block)
        if self.limit<=0 or self.block<1: raise ValueError('Invalid resources')
    def check(self,bytes_,label):
        if bytes_>self.limit: raise MemoryError(f'{label}: estimated {bytes_/1024**2:.1f} MiB exceeds {self.limit/1024**2:.1f} MiB; increase resources, not tolerances')
    def disk(self,bytes_):
        if bytes_>shutil.disk_usage(self.scratch).free*.8: raise OSError('Insufficient scratch space')
    def report(self,n,atoms,surface_n):
        m=atoms*surface_n; p=n*(n+1)//2
        return dict(orbitals=n,atoms=atoms,pairs=p,surface_points=m,dense_eri_bytes=8*n**4,dense_surface_bytes=8*m*m,packed_potential_bytes=8*m*p,memory_budget_bytes=self.limit,available_disk_bytes=shutil.disk_usage(self.scratch).free,block=self.block)
