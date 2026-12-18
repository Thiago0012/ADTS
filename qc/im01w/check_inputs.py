"""Gate the SC01 adapter, including forbidden cross-protocol replays."""
import json, os, sys, subprocess
from pathlib import Path
root=Path(__file__).resolve().parents[2]
raw=Path(os.environ['LAB'])/'raw'
inputs=Path(__file__).resolve().parent/'inputs'
gas=Path(os.environ.get('GAS','/workspace/IM01_lab/raw'))/'audit/extended/NH3'
def invoke(name,path,*opts,expect):
    dest=raw/name
    r=subprocess.run([str(root/'adts-im01'),str(path),'--out',str(dest),*opts],text=True,stderr=subprocess.STDOUT,stdout=subprocess.PIPE,cwd=root)
    (raw/(name+'.log')).write_text(r.stdout)
    assert r.returncode and expect in r.stdout,(name,r.stdout)
    assert not list((dest/'checkpoint').glob('*.json'))
    print(name,r.stdout.strip().splitlines()[-1])
invoke('reject_gas_cache',inputs/'saddle.inp','--resume-from',gas,'--replay-only',expect='checkpoint protocol mismatch')
invoke('reject_water_cache',root/'qc/im01/inputs/saddle.inp','--resume-from',raw/'NH3','--replay-only',expect='checkpoint protocol mismatch')
invoke('reject_gas_packet',inputs/'freq.inp','--from-ts',gas/'ts.json',expect='incompatible restart')
invoke('reject_grid_cache',inputs/'nh974.inp','--resume-from',raw/'NH3','--replay-only',expect='checkpoint protocol mismatch')
