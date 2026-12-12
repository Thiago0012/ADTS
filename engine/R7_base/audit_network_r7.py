import json,sys,tempfile,zipfile,hashlib
from pathlib import Path
ROOT=Path(__file__).resolve().parent;R6=ROOT.parent/'ADTS_Motor_Integrado_v0.18';sys.path.insert(0,str(R6/'ADTS_Motor_Independente_v0.17'))
import numpy as np
from network_r7 import assemble
from paths_r7 import distance
p=ROOT/'tests/amonia/amonia.json';a=json.loads(p.read_text());out={}
with tempfile.TemporaryDirectory() as d:
 d=Path(d);b=dict(a,protocol_id='incompatible-test-fixture');(d/'different.json').write_text(json.dumps(b));c=dict(a,status='inconclusive');(d/'incomplete.json').write_text(json.dumps(c));g=assemble([p,p,d/'different.json',d/'incomplete.json']);out['network_controls']=dict(nodes=len(g['nodes']),edges=len(g['edges']),duplicates=len(g['edges'][0].get('duplicates',[])),excluded=g['excluded']);assert len(g['nodes'])==2 and len(g['edges'])==1 and len(g['excluded'])==2
rows={r['name']:r for r in json.load(open(R6/'inputs.json'))};prov=json.load(open(R6/'raw_provenance.json'));verified=0
for r in prov:
 z=Path('/mnt/data')/('Rota_C(2).zip' if r['name'].startswith('C_') else 'Rota_P14.zip')
 with zipfile.ZipFile(z) as f:raw=f.read(r['archive_member'])
 assert hashlib.sha256(raw).hexdigest()==r['sha256'];verified+=1
out['source_members_verified']=verified
for route in ['C','P14']:
 a,b=rows[route+'_TS1_P'],rows[route+'_TS2_R'];assert a['el']==b['el'];r,ma=distance(np.array(a['x']),np.array(b['x']));out[route]=dict(shared_intermediate_RMSD_A=r,max_atom_A=ma,energy_delta_kcal=(a['reference_E']-b['reference_E'])*627.509474,source='archived ORCA minima only, not new ADTS connectivity')
Path('network_audit_r7.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
