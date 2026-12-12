"""Read-only preflight for user-local HPC deployment; not a scheduler certification."""
import bootstrap_r12
import os,sys,platform,shutil,json,importlib.metadata,tempfile
from pathlib import Path
from resources_r7 import available
from numba import njit
from threadpoolctl import threadpool_info

def main():
 p=Path(os.environ.get('ADTS_SCRATCH','.')).resolve()
 versions={k:importlib.metadata.version(k) for k in ('numpy','scipy','numba','threadpoolctl')}
 @njit
 def smoke(x):return x*x+1
 with tempfile.TemporaryDirectory(prefix='adts_doctor_',dir=p) as td:
  f=Path(td)/'check';f.write_text('ADTS');assert f.read_text()=='ADTS'
 assert smoke(3)==10
 print(json.dumps(dict(version='0.26',python=sys.version,platform=platform.platform(),dependencies=versions,affinity_cpus=len(os.sched_getaffinity(0)),available_memory_bytes=available(),scratch=str(p),scratch_free_bytes=shutil.disk_usage(p).free,slurm={k:v for k,v in os.environ.items() if k.startswith('SLURM_') and k in ('SLURM_JOB_ID','SLURM_CPUS_PER_TASK','SLURM_MEM_PER_NODE','SLURM_JOB_PARTITION')},thread_pools=threadpool_info(),jit_smoke='PASS',scratch_write='PASS'),indent=2))
if __name__=='__main__':main()
