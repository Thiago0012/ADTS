"""Multi-source candidate portfolio. Every energy is recalculated on the chosen CNDO-G surface.
No TS references used for selection; archived IRC and archived saddles explicitly separate.
"""
from discovery_r6 import read_xyz,xyz,align,vib,gradient,A,K
from pathlib import Path
import numpy as np,json,hashlib,shutil
D=Path(__file__).parent

def rms(x,y):return float(np.sqrt(np.mean(np.sum((align(x,y)-x)**2,axis=1)))*A)

def screen(el,x,y,proposals,charge,mult,out,orca_export=True):
 out=Path(out);out.mkdir(parents=True,exist_ok=True);y=align(x,y);v=(y-x).ravel();u=v/np.linalg.norm(v);rE=gradient(el,x,charge,mult)[0]['E'];pE=gradient(el,y,charge,mult)[0]['E'];rows=[];selected=[]
 for name,kind,z,origin in proposals:
  z=align(x,z);row=dict(name=name,kind=kind,origin=origin,x=z.tolist());rows.append(row)
  try:
   E,g=gradient(el,z,charge,mult);g=g.ravel();q=vib(z);uu=q@(q.T@u);uu/=np.linalg.norm(uu);perp=g-uu*(uu@g);row.update(E=E['E'],delta_R=(E['E']-rE)*K,full_gradient=float(np.linalg.norm(g)),perp_gradient=float(np.linalg.norm(perp)),progress=float((z-x).ravel()@v/(v@v)))
  except Exception as ex:row['error']=str(ex)
 # Select per provenance, preserve low/high energy and low perpendicular force, without claims of stationarity.
 for kind in sorted(set(r['kind'] for r in rows)):
  rr=[r for r in rows if r['kind']==kind and 'E' in r]
  if not rr:continue
  for reason,fn in [('low_perp',lambda r:r['perp_gradient']),('low_energy',lambda r:r['E']),('high_energy',lambda r:-r['E'])]:
   r=min(rr,key=fn)
   match=next((s for s in selected if s['kind']==kind and rms(np.array(s['x']),np.array(r['x']))<.035),None)
   if match:match['reasons'].append(reason);continue
   selected.append(dict(r,reasons=[reason]))
 for i,r in enumerate(selected):
  folder=out/f'{i+1:02}_{r["kind"]}_{r["name"]}';folder.mkdir(exist_ok=True);xyz(folder/'guess.xyz',el,np.array(r['x']),f'{r["kind"]}; exploratory, no TS certification');r['file']=str(folder.relative_to(out)/'guess.xyz');r['sha256']=hashlib.sha256((folder/'guess.xyz').read_bytes()).hexdigest()
  if orca_export:
   (folder/'engrad.inp').write_text('! WB97X-D3 6-31+G(d,p) NORI VeryTightSCF DEFGRID3 EnGrad\n%pal nprocs 8 end\n%maxcore 2000\n%cpcm\n smd true\n SMDsolvent "water"\nend\n* xyzfile '+str(charge)+' '+str(mult)+' guess.xyz\n')
   (folder/'optts.inp').write_text('! WB97X-D3 6-31+G(d,p) NORI VeryTightSCF DEFGRID3 VeryTightOpt OptTS NumFreq\n%pal nprocs 8 end\n%maxcore 2000\n%cpcm\n smd true\n SMDsolvent "water"\nend\n%geom\n Calc_Hess true\n NumHess true\n Recalc_Hess 5\n MaxIter 120\nend\n* xyzfile '+str(charge)+' '+str(mult)+' guess.xyz\n')
 result=dict(model='CNDO-G gas experimental',reference_eligible=False,E_R=rE,E_P=pE,all=rows,selected=selected);(out/'portfolio.json').write_text(json.dumps(result,indent=2));return result

if __name__=='__main__':
 root=Path('/mnt/data/adts_v5_work/V5');inp={r['name']:r for r in json.load(open(D/'inputs.json')) if not r['name'].endswith('_T')};seeds={r['name']:r for r in json.load(open(D/'endpoint_seeds.json'))};summary={}
 # Retain source copies for reproduction, before reading reference TS data.
 for key in ['C_TS1','C_TS2','P14_TS1','P14_TS2']:
  r,p=inp[key+'_R'],inp[key+'_P'];el=r['el'];assert el==p['el'];props=[];dest=D/'portfolio_sources'/key;dest.mkdir(parents=True,exist_ok=True)
  def add(f,n,k):
   e,z=read_xyz(f);assert e==el;target=dest/f'{k}_{n}.xyz';(shutil.copyfile(f,target) if Path(f).resolve()!=target.resolve() else None);props.append((n,k,z,dict(file=str(target.relative_to(D)),sha256=hashlib.sha256(target.read_bytes()).hexdigest())))
  for f in sorted((root/'candidates'/key).glob('*/guess.xyz')):add(f,f.parent.name,'endpoint')
  add(root/'priority_jobs'/key/'02_arc_cubic_gap8/guess.xyz','gap17','irc_memory')
  z=np.array(seeds[key+'_seed']['x']);target=dest/'reduced_seed.xyz';xyz(target,el,z,'Prior endpoint-only CNDO-G reduced saddle');add(target.with_name(target.name),'seed','reduced')
  for f in sorted((D/'search'/key).glob('candidate*.xyz')):add(f,f.stem,'relaxed')
  if key=='C_TS2':
   for n,f in [('alt1','TS2.0/OptTS/ts.xyz'),('alt2','TS2.0/OptTS2.0/ts2.0.xyz')]:add(root.parent/'Rota_C'/f,n,'archived_alt')
  # Freeze all candidate rankings before reading TS reference geometries.
  a=screen(el,np.array(r['x']),np.array(p['x']),props,-1,1,D/'portfolio'/key);summary[key]=dict(count=len(a['all']),selected=len(a['selected']),success=sum('E'in z for z in a['all']),kinds=sorted(set(z['kind'] for z in a['all'])));print(key,summary[key],flush=True)
 (D/'portfolio_summary.json').write_text(json.dumps(summary,indent=2))
