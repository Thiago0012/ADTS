import bootstrap
import json,sys,csv
from pathlib import Path
from input_r7 import write_xyz,xyz_text
import numpy as np

def export(source,dest):
 d=json.loads(Path(source).read_text());out=Path(dest);out.mkdir(parents=True,exist_ok=False);els=d['elements'];K=627.509474
 with (out/'edges.tsv').open('w') as f:
  f.write('TS\tminimum_1\tminimum_2\tenergy_Eh\tbarrier_1_kcal_mol\tbarrier_2_kcal_mol\tstatus\n')
  for i,e in enumerate(d['edges']):
   a,b=e['ends'];f.write(f'{i}\t{a}\t{b}\t{e["E"]:.12f}\t{(e["E"]-d["nodes"][a]["E"])*K:.8f}\t{(e["E"]-d["nodes"][b]["E"])*K:.8f}\t{e["status"]}\n');write_xyz(out/f'TS{i:03}.xyz',els,np.array(e['x']),e['status'])
 for i,n in enumerate(d['nodes']):write_xyz(out/f'M{i:03}.xyz',els,np.array(n['x']),'nuclear minimum')
 for i,p in enumerate(d['pairs']):
  for j,c in enumerate(p['candidates']):
   for k,b in enumerate(c.get('branches',[])):
    (out/f'pair{i:03}_cand{j:03}_branch{k}.trj.xyz').write_text(''.join(xyz_text(els,np.array(t['x']),f'E={t["E"]:.12f} Eh; numeric descent') for t in b['path']))
 (out/'summary.out').write_text(f'ADTS R9\nStatus: {d["status"]}\n{len(d["nodes"])} minima, {len(d["edges"])} nuclear connections\n'+d['warning']+'\n');(out/'network.json').write_text(json.dumps(d,indent=2))
if __name__=='__main__':export(*sys.argv[1:])
