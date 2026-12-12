import sys,json,hashlib,shutil
from pathlib import Path
from adts import execute
p=Path('examples/agua.inp');dest=Path('tests/agua_final');out={};out['first_rc']=execute(p,dest,False);f=dest/'agua.json';a=json.loads(f.read_text());out['energy']=a['E'];out['first_calls']=a['new_evaluations'];out['restart_rc']=execute(p,dest,True);b=json.loads(f.read_text());out.update(restart_calls=b['new_evaluations'],restart_reused=b['reused_checkpoints'],restart_delta=b['E']-a['E']);before=f.read_bytes();p2=Path('examples/agua_modified.inp');p2.write_text(p.read_text().replace('PBE0','PBE'));out['changed_restart_rc']=execute(p2,dest,True);out['original_result_preserved']=before==f.read_bytes();p2.unlink();
from input_r7 import parse
p3=Path('examples/bad.inp');p3.write_text(p.read_text().replace('threads 2','unsupported 2'))
try:parse(p3);out['unknown_rejected']=False
except ValueError:out['unknown_rejected']=True
p3.unlink();Path('io_r7_final.json').write_text(json.dumps(out,indent=2));print(out)
