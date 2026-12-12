"""New target-PES energy samples on a geometrically generated INT04 path.
Does not reuse ORCA TS or energies. No stationarity claim.
"""
import bootstrap_r10
from pathlib import Path
import json,time,numpy as np
from idpp_r9 import gen
from input_r7 import read_xyz,write_xyz
from fast_eri import install
from engine_r5 import scf
from resources_r7 import Resources
from solvent_r7 import BlockField
import smooth_solvent_r4 as sm
from paths_r7 import align
R=Path('../R9/real_inputs');O=Path('real_mesh');O.mkdir(exist_ok=True);res=Resources(1000,O/'scratch',256)
els,x=read_xyz(R/'INT1.xyz');e,y=read_xyz(R/'INT04.xyz');assert els==e;paths,j=gen(x,y,5);p=paths[j];(O/'geometry_paths.json').write_text(json.dumps(dict(paths=paths,selected=j),indent=2));install();sm.SmoothField=lambda els,x,b,z,eps,n:BlockField(els,x,b,z,eps,n,res,'dense')
for i in (1,3):
 z=np.array(p[i]['x']);write_xyz(O/f'INT04_t{p[i]["t"]:.2f}.xyz',els,z,'IDPP path, no TS reference');t=time.monotonic();print('BEGIN',i,flush=True)
 try:
  out,d=scf(els,z,-2,1,'sto-3g','pbe0',grid=(24,10,20),eri='dense',dielectric=78.4,surface_n=200,details=True);d['field'].close();out.update(seconds=time.monotonic()-t,progress=p[i]['t'],E_relative_to_archived_R8_INT1=(out['E']+1168.517236593689)*627.509474);(O/f'sample{i}.json').write_text(json.dumps(out,indent=2));print(i,out['E'],out['E_relative_to_archived_R8_INT1'],out['seconds'],flush=True)
 except Exception as ex:import traceback;traceback.print_exc();(O/f'sample{i}.failed.json').write_text(json.dumps(dict(error=repr(ex))))
