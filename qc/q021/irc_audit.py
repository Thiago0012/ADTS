"""Audit measured path, cost and geometry. Never extrapolate a chemical edge."""
from common import *
import csv
p=raw/'G4';a=read(p/'IRC/data.json');ir=a['irc']
m=np.array(a['m']);start=np.array(ir['origin_bohr'])
target=np.loadtxt(raw/'G2/HF_complexo.xyz',usecols=(1,2,3),skiprows=2)/.529177210903
dist=align(start,target,m)[0]
report=dict(status=ir['status'],edges=ir['edges'],physical=a['physical'],logical=a['logical'],
            reference_distance=dist,endpoint_source='archived external HF complex; planning estimate only',branches=[])
rows=[]
for i,b in enumerate(ir['branches']):
    energies=[];xyz=[]
    for j,f in enumerate(b['path']):
        x=np.array(f['cartesian_bohr']);energy=f['E'];energies.append(energy)
        assert f['evaluation_id']==key(a['pid'],x)
        r1,r2=norm(x[0]-x[4]),norm(x[0]-x[5])
        rows.append(dict(branch=i,sign=b['sign'],level=b['level'],point=j,arc=f['arc'],E_Eh=energy,
            gR=f['stationarity_norm'],r15_bohr=r1,r16_bohr=r2,xi_bohr=r1-r2,key=f['evaluation_id']))
        xyz.append(f"6\n{j} E={energy} Eh arc={f['arc']} bohr sqrt(u)\n"+''.join(
            e+' '+' '.join(f'{v:.17g}' for v in y)+'\n' for e,y in zip(['C','H','H','H','Cl','Cl'],x*.529177210903)))
    (p/f'branch_{i}.xyz').write_text(''.join(xyz))
    info=dict(level=b['level'],sign=b['sign'],steps=b['accepted'],rejected=len(b['rejections']),
        path_points=len(b['path']),arc=b['arc'],calls=b['new_calls'],status=b['status'],
        descending=bool(np.all(np.diff(energies)<0)),warnings=b['warnings'])
    if i==0 and b['arc']>0:
        # Two signs, twice the mesh density at level 1. Also give a same-density estimate.
        report.update(pilot_linear_estimate=6*dist*b['new_calls']/b['arc']+4*52,
                      equal_density_estimate=4*dist*b['new_calls']/b['arc']+4*52,
                      note='Cost screen only. Local step changes, method switches and endpoint geometry are unknown.')
    report['branches'].append(info)
if rows:
    with open(p/'Q021_IRC_PATH.csv','w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader();w.writerows(rows)
save_json(p/'Q021_IRC_AUDIT.json',report)
print(report['status'],report.get('pilot_linear_estimate'),report.get('equal_density_estimate'))
for b in report['branches']:print({k:v for k,v in b.items() if k!='warnings'})
