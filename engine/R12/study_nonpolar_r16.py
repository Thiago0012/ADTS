"""Small proof-of-workflow using approximate UFF geometries supplied as JSON.
Not a production parametrization. Fixed-geometry HF/STO-3G GC2/590.
"""
import bootstrap_r12
import json,tempfile,argparse
from pathlib import Path
import numpy as np
from numba import set_num_threads,config
from threadpoolctl import threadpool_limits
from engine_r16 import scf
from resources_r7 import Resources
from nonpolar_r16 import area_features,HARTREE_KCAL
from fit_nonpolar_r16 import fit
from solvent import BOHR

def main():
 p=argparse.ArgumentParser();p.add_argument('geometries');p.add_argument('output');a=p.parse_args();d=json.loads(Path(a.geometries).read_text());out=dict(protocol='HF/STO-3G fixed approximate UFF geometries, GC2/590, epsilon=78.4, no thermal/relaxation corrections; all values kcal/mol, equal-concentration convention assumed',elements=['C','H','O'],records=[])
 def save():Path(a.output).write_text(json.dumps(out,indent=2,allow_nan=False))
 P=dict(schema='ADTS-SOLV-SASA-1',id='pilot-fit',provenance='SASA feature calculation only',probe_angstrom=.4,width_bohr=.25,points=590,radii_angstrom={'H':1.2,'C':1.7,'O':1.52},gamma_kcal_mol_A2={'H':0.,'C':0.,'O':0.})
 set_num_threads(min(4,config.NUMBA_NUM_THREADS))
 with tempfile.TemporaryDirectory() as td,threadpool_limits(limits=2):
  res=Resources(1400,td,128)
  for row in d:
   els=row['elements'];x=np.array(row['coords_angstrom'])/BOHR;kw=dict(name='sto-3g',method='hf',res=res,chol_tol=1e-10);eg=scf(els,x,**kw)['E'];es=scf(els,x,**kw,dielectric=78.4,surface_n=590,surface_scheme='lebedev-gc2')['E'];areas,_=area_features(els,x,P);out['records'].append(dict(id=row['id'],split=row['split'],reference=row['reference'],experimental_kcal_mol=row['experimental_kcal_mol'],gas_E=eg,solution_E=es,electrostatic_transfer_kcal_mol=(es-eg)*HARTREE_KCAL,area_by_element_A2={e:float(sum(v for v,k in zip(areas,els) if k==e)) for e in out['elements']}));save();print(row['id'],out['records'][-1]['electrostatic_transfer_kcal_mol'],flush=True)
 out['fit']=fit(out['records'],out['elements']);save();print(json.dumps(out['fit'],indent=2),flush=True)
if __name__=='__main__':main()
