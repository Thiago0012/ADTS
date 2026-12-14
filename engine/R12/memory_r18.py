"""Atomic, protocol-scoped occupied orbital guesses; never scientific results."""
from pathlib import Path
import os, tempfile, hashlib, numpy as np
from scf_control_r17 import OrbitalMemory

class PersistentMemory(OrbitalMemory):
 def __init__(self,folder,protocol,capacity=8):
  super().__init__(capacity);self.folder=Path(folder);self.protocol=protocol;self.folder.mkdir(exist_ok=True)
  self.rejected=0
  for p in sorted(self.folder.glob('*.npz'),key=lambda p:p.stat().st_mtime_ns)[-capacity:]:
   try:
    if p.is_symlink():raise ValueError('symlink')
    with np.load(p,allow_pickle=False) as d:
     if str(d['protocol'])!=protocol:continue
     x=d['x'];ca=d['ca'];cb=d['cb']
     if x.ndim!=2 or x.shape[1]!=3 or ca.ndim!=2 or cb.ndim!=2 or ca.shape[0]!=cb.shape[0] or not all(np.isfinite(v).all() for v in (x,ca,cb)):raise ValueError('shape/nonfinite')
     digest=self.digest(x,ca,cb)
     if str(d['checksum'])!=digest:raise ValueError('checksum')
     self.items.append((x,(ca,cb)))
   except (ValueError,OSError,KeyError,EOFError):self.rejected+=1
 def digest(self,x,ca,cb):
  h=hashlib.sha256(self.protocol.encode())
  for a in (x,ca,cb):h.update(str(a.shape).encode());h.update(np.ascontiguousarray(a,dtype='<f8').tobytes())
  return h.hexdigest()
 def remember(self,x,C,occ):
  super().remember(x,C,occ);x,(ca,cb)=self.items[-1];key=hashlib.sha256(np.ascontiguousarray(x,dtype='<f8').tobytes()).hexdigest();p=self.folder/(key+'.npz')
  fd,tmp=tempfile.mkstemp(dir=self.folder,prefix='.orbitals-',suffix='.npz')
  try:
   with os.fdopen(fd,'wb') as f:np.savez(f,protocol=self.protocol,x=x,ca=ca,cb=cb,checksum=self.digest(x,ca,cb));f.flush();os.fsync(f.fileno())
   os.replace(tmp,p)
  finally:
   if os.path.exists(tmp):os.unlink(tmp)
  for old in sorted(self.folder.glob('*.npz'),key=lambda p:p.stat().st_mtime_ns)[:-self.capacity]:old.unlink()
