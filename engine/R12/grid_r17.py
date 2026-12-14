"""Geometry-local exact reuse of the R9 quadrature arrays, memory-bounded."""
from grid_r9 import BlockGrid as ReferenceGrid
from adjoint_r12 import emit
import time
import numpy as np
from grid_kernel_r17 import prepare_points


def cache_plan(n,atoms,order,limit,enabled=True):
    from math import prod
    points=atoms*prod(order);size=8*points*(1+4*n)
    # Reserve at least 80% for all other phases. This is not an RSS guarantee.
    budget=min(limit//5,4*1024**3)
    return dict(points=points,bytes=int(size),budget=int(budget),mode='memory' if enabled and size<=budget else 'stream')

class BlockGrid(ReferenceGrid):
    def __init__(self,*args,cache=True,accelerated=True,**kw):
        super().__init__(*args,**kw)
        self.cache_info=cache_plan(len(self.b[0]),len(self.x),(len(self.pts),1,1),self.res.limit,cache)
        self.accelerated=accelerated;self.cached=None;self.builds=0;self.hits=0;self.prepare_s=0.;self.compute_s=0.;self.last=None
        emit(self.res,'XC_CACHE_PLAN',**self.cache_info)
    def generate(self):
        if not self.accelerated:
            yield from super().blocks();return
        B=self.res.block;n=len(self.b[0]);chunk=B*max(1,min(8,2048//B))
        if 8*chunk*(4*n+len(self.x)*4+10)>self.res.limit//10:chunk=B
        for owner in range(len(self.x)):
            for start in range(0,len(self.pts),chunk):
                pts=self.pts[start:start+chunk]+self.x[owner];weights=self.weights[start:start+len(pts)]
                w,A,G=prepare_points(pts,weights,self.x,self.R,owner,*self.b)
                if not np.isfinite(w).all():raise RuntimeError('Invalid Becke partition')
                for j in range(0,len(w),B):
                    yield w[j:j+B],A[j:j+B],G[:,j:j+B]
    def blocks(self):
        if self.cached is not None:
            self.hits+=1
            yield from self.cached;return
        self.builds+=1
        if self.cache_info['mode']=='stream':
            yield from self.generate();return
        t=time.perf_counter();items=[]
        try:
            for block in self.generate():
                for arr in block:arr.flags.writeable=False
                items.append(block)
        except MemoryError:
            items.clear();self.cache_info['mode']='stream'
            emit(self.res,'XC_CACHE_FALLBACK',reason='allocation failed')
            yield from self.generate();return
        self.cached=items;self.prepare_s+=time.perf_counter()-t
        emit(self.res,'XC_CACHE_READY',blocks=len(items),bytes=sum(a.nbytes for b in items for a in b),wall_s=self.prepare_s)
        yield from items
    def compute(self,D):
        t=time.perf_counter();r=super().compute(D);self.compute_s+=time.perf_counter()-t;self.last=r[0];return r
    def stats(self):return dict(**self.cache_info,accelerated=self.accelerated,builds=self.builds,hits=self.hits,prepare_s=self.prepare_s,compute_s=self.compute_s)
    def release(self):self.cached=None
