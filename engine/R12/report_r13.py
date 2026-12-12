"""Native text output, live append and explicit provenance for derived exports."""
import csv,json,os,time,datetime
from pathlib import Path
import numpy as np
from search_r9 import dump,K
from input_r13 import xyz_text,write_xyz

class Report:
    def __init__(self,folder,stem,els,resume=False):
        self.folder=Path(folder);self.stem=stem;self.els=els;self.t=time.monotonic();self.resume=resume;self.context="single_structure"
        self.out=self.path('.out');self.stream=self.out.open('a' if resume else 'x',buffering=1,encoding='utf8')
        self.event('RESUMED_SESSION' if resume else 'ADTS_VERSION',version='0.25',timestamp=datetime.datetime.now().astimezone().isoformat())
    def path(self,suffix):return self.folder/(self.stem+suffix)
    def line(self,s):self.stream.write(s+'\n');self.stream.flush()
    def event(self,stage,**kw):
        if stage=='ENDPOINT_OPTIMIZATION':self.context=kw['label']
        self.line(f'[{time.monotonic()-self.t:12.2f} s] {stage} '+ ' '.join(f'{k}={v}' for k,v in kw.items()))
    def table(self,path,header,row):
        new=not path.exists()
        with path.open('a',newline='',encoding='utf8') as f:
            w=csv.writer(f);w.writerow(header) if new else None;w.writerow(row);f.flush()
    def scf(self,key,x,out):
        e=out['E'];self.line(f'FINAL SINGLE POINT ENERGY  {e:.14f} Eh  evaluation={key}')
        self.event('ELECTRONIC_RESULT',evaluation=key,iterations=out['iterations'],residual=out['residual'],S2=out['S2'],solvation_Eh=out.get('solvation_electrostatic',0))
        self.table(self.path('.energies.csv'),['evaluation','stage','E_Eh','gradient_norm_Eh_per_bohr'],[key,'SCF_CONVERGED',e,''])
        with self.path('.trj.xyz').open('a') as f:f.write(xyz_text(self.els,x,f'evaluation={key} SCF E_Eh={e:.14f}; evaluation trajectory, not MEP'))
        write_xyz(self.path('.last_scf.xyz'),self.els,x,f'last converged SCF E_Eh={e:.14f}; not necessarily stationary')
    def gradient(self,key,e,g,x):
        norm=float(np.linalg.norm(g));self.event('GRADIENT_COMPLETE',evaluation=key,E_Eh=e,norm_Eh_per_bohr=norm,max_abs_Eh_per_bohr=float(np.max(abs(g))))
        self.table(self.path('.energies.csv'),['evaluation','stage','E_Eh','gradient_norm_Eh_per_bohr'],[key,'GRADIENT_COMPLETE',e,norm])
        np.savetxt(self.path('.last.grad'),g,header=f'ADTS Cartesian gradient; Eh/bohr; evaluation {key}; E_Eh {e:.14f}; atom order input')
        write_xyz(self.path('.last_gradient.xyz'),self.els,x,f'last complete gradient, E_Eh={e:.14f}')
    def opt(self,cycle,x,e,gn):
        self.event('GEOMETRY_OPTIMIZATION_CYCLE',cycle=cycle,E_Eh=e,norm_Eh_per_bohr=gn)
        self.table(self.path('.opt'),['structure','cycle','E_Eh','gradient_norm_Eh_per_bohr'],[self.context,cycle,e,gn])
        with self.path('.opt.trj.xyz').open('a') as f:f.write(xyz_text(self.els,x,f'optimization cycle {cycle} E_Eh={e:.14f}'))
    def classification(self,base,x,c,write_geometry=True):
        base=Path(base)
        if write_geometry:write_xyz(Path(str(base)+'.xyz'),self.els,x,c['kind']+' nuclear classification; E_Eh='+str(c['E']))
        if 'frequencies_cm1' in c:
            np.savetxt(Path(str(base)+'.freq'),c['frequencies_cm1'],header='ADTS vibrational frequencies cm^-1; negative means imaginary; nuclear classification: '+c['kind'])
        if 'projected_hessian' in c:
            with Path(str(base)+'.hess').open('w') as f:
                f.write('# ADTS projected mass-weighted Hessian, Eh/(bohr^2 amu); NOT ORCA format\n')
                np.savetxt(f,c['projected_hessian']);f.write('# Cartesian chart Q (bohr / mass-weighted coordinate), x=x0+Qq\n');np.savetxt(f,c['chart_bohr_per_sqrt_amu'])
    def sample(self,pair,label,s):
        paths=self.folder/(self.stem+'_caminhos');paths.mkdir(exist_ok=True)
        safe=''.join(c if c.isalnum() or c in '-_' else '_' for c in label)
        base=paths/f'par_{pair[0]:03}_{pair[1]:03}_{safe}_amostragem'
        with base.with_suffix('.trj.xyz').open('a') as f:f.write(xyz_text(self.els,s['cartesian_bohr'],f"t={s['t']} E_Eh={s['E']}; raw sample"))
        self.table(base.with_suffix('.csv'),['t','E_Eh','gradient_chart','transverse_gradient_chart'],[s['t'],s['E'],s['gradient'],s['perp']])
        self.event('PES_SAMPLE',pair=pair,path=label,t=s['t'],E_Eh=s['E'],transverse=s['perp'])
    def network(self,r):
        dump(self.path('.network.json'),r)
        self.event('NETWORK_UPDATE',status=r['status'],nodes=len(r['nodes']),edges=len(r['edges']),pairs=len(r['pairs']))
        if not (r['nodes'] or r['pairs']):return
        paths=self.folder/(self.stem+'_caminhos');paths.mkdir(exist_ok=True)
        for i,n in enumerate(r['nodes']):write_xyz(paths/f'MIN_{i:03}.xyz',self.els,n['x'],f"nuclear minimum E_Eh={n['E']:.14f}")
        for i,a in enumerate(r['endpoints']):self.classification(paths/f'extremo_{i:03}',a['x'],a['classification'])
        for i,p in enumerate(r['pairs']):
            for j,t in enumerate(p.get('paths',[])):
                samples=t['samples'];f=paths/f'par_{i:03}_traco_{j:02}.trj.xyz';f.write_text(''.join(xyz_text(self.els,s['cartesian_bohr'],f"t={s['t']} E_Eh={s['E']:.14f} sampled trace, not certified MEP") for s in samples))
                with (paths/f'par_{i:03}_traco_{j:02}.csv').open('w',newline='') as fp:
                    w=csv.writer(fp);w.writerow(['t','E_Eh','relative_kcal_mol','transverse_gradient_chart']);w.writerows((s['t'],s['E'],(s['E']-samples[0]['E'])*K,s['perp']) for s in samples)
            for j,c in enumerate(p.get('candidates',[])):
                label=f'par_{i:03}_candidato_{j:03}';self.classification(paths/label,c['x'],c['classification'])
                for k,b in enumerate(c['branches']):
                    (paths/f'{label}_ramo_{k}.trj.xyz').write_text(''.join(xyz_text(self.els,t['x'],f"E_Eh={t['E']:.14f}; {b['status']}") for t in b['path']))
        with self.path('.edges.tsv').open('w',newline='') as f:
            w=csv.writer(f,delimiter='\t');w.writerow(['edge','from','to','E_TS_Eh','barrier_from_kcal_mol','barrier_to_kcal_mol','status'])
            for i,e in enumerate(r['edges']):
                a,b=e['ends'];w.writerow([i,a,b,e['E'],(e['E']-r['nodes'][a]['E'])*K,(e['E']-r['nodes'][b]['E'])*K,e['status']]);write_xyz(paths/f'TS_{i:03}.xyz',self.els,e['x'],e['status'])
        if 'rankings' in r:
            with self.path('.paths.csv').open('w',newline='') as f:
                w=csv.writer(f);w.writerow(['start','end','rank','node_sequence','TS_sequence','bottleneck_E_Eh','barrier_kcal_mol','enumeration_truncated'])
                for pair in r['rankings']:
                    routes=sorted(pair['paths'],key=lambda p:p['barrier_kcal'])
                    for j,p in enumerate(routes):w.writerow([pair['start'],pair['end'],j+1,'>'.join(map(str,p['nodes'])),'>'.join(map(str,p['edges'])),p['max_TS_E'],p['barrier_kcal'],pair['truncated']])
                    if routes:self.event('PATH_RANKING',start=pair['start'],end=pair['end'],count=len(routes),lowest_kcal_mol=routes[0]['barrier_kcal'],highest_sampled_kcal_mol=routes[-1]['barrier_kcal'],truncated=pair['truncated'])
            self.line('Rankings are electronic bottlenecks of verified sampled connections, not rates or globally complete paths.')
    def close(self):self.stream.close()
