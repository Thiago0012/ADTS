"""One-time extraction for self-contained comparison. Never imported as native records."""
from jobs3153 import *
for name in ['trans','cis','NH3','HCN','water','cisW']:
    src={'trans':'peroxide/seed_00','cis':'peroxide/seed_01','NH3':'NH3','HCN':'HCN','water':'water','cisW':'cis'}
    source=base/src[name]/'result.json'
    r=read(source)
    c=r['certificate']
    old=dict(source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),protocol=r['protocol'],status=r['status'],
             certificate={k:c[k] for k in ['protocol','E','geometry_bohr','masses_u','cartesian_modes','unstable_mode','frequencies_cm1']},
             audit=dict(endpoints=[dict(verified=a['verified']) for a in r['audit']['endpoints']]))
    (here/'reference_data').mkdir(exist_ok=True)
    save_json(here/'reference_data'/(name+'.json'),old)
for name in ['SiH2O_evd_path','SiOH4_refine']:
    source=Path('/workspace/W_lab/raw')/name/'result.json'
    r=read(source)
    old=dict(source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),protocol=r['protocol'],status=r['status'],
             x=r['x'] if 'x' in r else r['optimization']['x'],audit=r.get('audit'))
    save_json(here/'reference_data'/(name+'.json'),old)
for name,source in [('AlOH',Path('/workspace/IM01_lab/raw/transfer/AlOH_bdf/data.json')),
                    ('SiOH4',Path('/workspace/IM01_lab/raw/bridge/SiOH4_center/data.json')),
                    ('SiH2O',Path('/workspace/W_lab/raw/SiH2O_evd_path/result.json'))]:
    a=read(source);r=a.get('result',a)
    c=r['certificate']
    save_json(here/'reference_data'/(name+'.json'),dict(source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),
        status=r['status'],certificate={k:c[k] for k in ['E','geometry_bohr','masses_u','unstable_mode','frequencies_cm1']}))
