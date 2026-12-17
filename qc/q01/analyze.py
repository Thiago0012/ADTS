"""No new oracle calls. Transport all comparisons to the reference mass chart."""
from qualify import *
from freq_r314 import CM
import csv,hashlib
from collections import Counter
out=here/'results'
out.mkdir(exist_ok=True)
arr=np.asarray
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def digest(x):return hashlib.sha256(np.array(x,'<f8').tobytes()).hexdigest()
def csvwrite(file,rows):
    with open(out/file,'w') as f:
        w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for row in rows for k in row)))
        w.writeheader()
        w.writerows(rows)

def electronic(base):
    a=[load(f)['electronic'] for f in base.glob('*.scf.json')]
    if not a:return {}
    b=[t['scf_control'] for t in a]
    water=[t['solvent_meta'] for t in a if t.get('solvent_meta')]
    return dict(records=len(a),max_scf_residual=max(t['residual'] for t in a),
                min_gap_Eh=min(min(t['orbital_gaps_Eh']) for t in b),
                min_projection=min((t['projection_min'] for t in b if t.get('projection_min') is not None),default=None),
                occupations=sorted(set((t['na'],t['nb']) for t in a)),guesses=dict(Counter(t['guess'] for t in b)),
                ranks=sorted(set(t['eri_meta']['rank'] for t in a)),
                pivot_orders=len(set(tuple(t['eri_meta']['pivots']) for t in a)),
                scf_iterations=sum(t['iterations'] for t in a),
                surface_residual=max((t['surface_residual'] for t in water),default=None),
                solvent_E_range=[min(t['electrostatic_energy'] for t in water),max(t['electrostatic_energy'] for t in water)] if water else None)
def compare_modes(A,B,blocks):
    w,L=np.linalg.eigh(A)
    v,R=np.linalg.eigh(B)
    df=abs(signed_cm(w)-signed_cm(v))
    dist=[norm(L[:,i:j]@L[:,i:j].T-R[:,i:j]@R[:,i:j].T,2) for i,j in blocks]
    return dict(dH=norm(A-B,2),max_dcm=max(df),max_projector=max(dist),df_cm1=df,
                projector=dist,allowed_fraction=max(df/np.maximum(1,.001*abs(signed_cm(v)))),
                same_sign=np.array_equal(np.sign(w),np.sign(v)),ref_cm1=signed_cm(v))
def details(c):
    return np.array(c['projected_hessian']),np.array(c.get('chart_Q',c.get('chart_bohr_per_sqrt_amu')))
def compare(s,n,source,c,record):
    A,Q=details(c)
    ref=load(raw/'ref'/n/'data.json')
    refQ=arr(ref['Q'])
    masses=np.repeat(ref['m'],3)
    T=refQ.T@(masses[:,None]*Q)
    R=T@A@T.T
    V=arr(ref['H'])
    orig=load(raw/'Q01'/n/'run.adts/run.results/r314/result.json')['certificate']
    blocks=orig['mode_clusters']
    d=compare_modes(R,V,blocks)
    d['transport_metric']=norm(T.T@T-np.eye(T.shape[0]),2)
    d['ref_asym']=ref['asym']
    d['reference_geometry_delta_bohr']=norm(arr(s['geometry_bohr'])-arr(ref['x']))
    d['reference_rigid_max']=max(a['rigid'] for a in ref['points'])
    if 'mixed' in ref:
        q=refQ.T@(masses*ref['mixed']['direction'])
        u=refQ.T@(masses*ref['scans'][0]['direction'])
        y=refQ.T@ref['mixed']['HVP']
        b=refQ.T@ref['scans'][3]['HVP']
        d.update(mixed_HVP_error=norm(R@q-y),mixed_reciprocity=abs(u@y-q@b))
    if 'scans' in ref:
        for p in ref['scans']:
            q=refQ.T@(masses*p['direction'])
            scans.append(dict(source=source,h=p['h'],uHu=q@R@q,FDg=p['ugu'],FDE=p['D2'],
                              D1_minus_gu=p['D1']-p['gu'],HVP_error=norm(R@q-refQ.T@p['HVP']),
                              cancellation=p['cancellation_scale']))
    if 'cartesian_modes' in c and n in ('TS','WT'):
        z=arr(c['cartesian_modes'])[:,0].reshape(-1,3)
        x=arr(s['geometry_bohr'])
        v=np.cross(x[2]-x[1],x[3]-x[1])
        d.update(inversion_amplitude=abs((z[0]-z[1:].mean(axis=0))@(v/norm(v))),
                 N_participation=c['atomic_participation'][0][0],z_displacements=z[:,2])
    if 'audits' in c and 'symmetric' in c['audits'][-1]:
        a=c['audits']
        d.update(Richardson_delta=norm(T@(2*arr(a[-1]['symmetric'])-a[-2]['symmetric'])@T.T-V,2))
    record.update(Hnorm=norm(A,2),**{k:d[k] for k in ('dH','max_dcm','max_projector','same_sign')})
    stats[source]=d

def process():
    for f in sorted(raw.glob('*/*/run.adts/run.summary.json')):
        p=f.parent
        tag,n=p.relative_to(raw).parts[:2]
        key=tag+'/'+n
        s=load(f)
        path=p/'run.results/r314/result.json'
        r=load(path) if path.exists() else {}
        a=r.get('accounting',{})
        c=r.get('certificate') or s.get('classification') or {}
        ev=p/'.adts_work/run/checkpoint'
        b=electronic(ev)
        energy[key]=b
        files=[load(q) for q in ev.glob('*.json') if not q.name.endswith('.scf.json')]
        m=s['masses_amu']
        geom=s.get('geometry_bohr',r.get('x'))
        first=min(files,key=lambda q:norm(arr(q['x'])-geom)) if files and geom is not None else None
        g=np.array(first['g']) if first else None
        rigid=norm(chart(arr(first['x']),m).rigid.T@(g.ravel()/np.sqrt(np.repeat(m,3)))) if first else None
        resumed=key=='negative/disk'
        costs=load(p.parent/('same_resume.json' if resumed else 'run.json'))
        w=c.get('frequencies_cm1',[])
        row=dict(case=key,method=s['energy_model']['method'],basis=(p.parent/'run.inp').read_text().split()[2],
                 phase='SC01-590' if s.get('molecular_frame') else 'gas',grid=s['grid'],mass_u=m,
                 geometry_sha256=digest(geom) if geom is not None else '',protocol=s['protocol'],
                 E=s.get('E',first['E'] if first else None),g_cart=norm(g) if first else None,rigid=rigid,
                 h=[v['step'] for v in c.get('audits',c.get('hessian_audits',[]))],
                 d=len(w) or None,index=c.get('index'),cm1=w,indicator=c.get('error_indicator',c.get('cut')),
                 metric=c.get('metric_error'),leak=c.get('rigid_leakage'),relative_residual=c.get('relative_residual'),
                 requests=a.get('requests',3+c['hessian_evaluations_requested'] if 'hessian_evaluations_requested' in c else None),distinct=a.get('unique_successful_Eg',len(files) if files else None),new=s['new_evaluations'],
                 scf_records=s['scf_checkpoints'],new_scf=s['scf_checkpoints']-s['reused'],disk_reuse=s['reused'],driver_wall_s=s['seconds'],
                 total_s=costs['wall']+load(p.parent/('same_plan.json' if resumed else 'plan.json'))['wall'],process_peak_MiB=s['peak_RSS_MiB'],bytes=costs['bytes'],
                 mean_driver_s_per_new=s['seconds']/s['new_evaluations'] if s['new_evaluations'] else None,
                 status=s['status'],reason=s.get('error',r.get('reason',c.get('status',r.get('status')))),
                 exit=s['exit_code'],evidence=str(f.relative_to(raw)))
        if tag in ('R22','P01','Q01','warmR22') and w and (raw/'ref'/n/'data.json').exists():
            compare(s,n,key,c,row)
        if tag=='map' and (raw/'Q01'/n/'run.adts/run.summary.json').exists():
            p0=raw/'Q01'/n/'run.adts'
            s0=load(p0/'run.summary.json')
            c0=load(p0/'run.results/r314/result.json')['certificate']
            perm=P[len(m)]
            L=np.kron(np.eye(len(m))[perm],rot)
            m3=np.repeat(m,3)
            g0=arr(c0['samples'][0]['g'])
            d=dict(rigid=rigid,status=s['status'],dE=first['E']-c0['E'],dg=norm(g.ravel()-L@g0.ravel()))
            if w:
                A,Q=details(c)
                B,U=details(c0)
                T=U.T@(m3[:,None]*(L.T@Q))
                d.update(compare_modes(T@A@T.T,B,c0['mode_clusters']))
                row.update({k:d[k] for k in ('dH','max_dcm','max_projector','same_sign')})
            maps[n]=d
        if resumed:
            orig=load(p.parent/'original/run.summary.json')
            cost=load(p.parent/'run.json')
            rows.append(dict(row,case='negative/disk_original',new=orig['new_evaluations'],new_scf=orig['scf_checkpoints'],
                             disk_reuse=0,driver_wall_s=orig['seconds'],total_s=cost['wall']+load(p.parent/'plan.json')['wall'],
                             bytes=cost['bytes'],mean_driver_s_per_new=orig['seconds']/orig['new_evaluations'],
                             evidence='negative/disk/original/run.summary.json'))
        rows.append(row)
    for f in sorted(raw.glob('ref/*/data.json')):
        r=load(f)
        energy['ref/'+r['label']]=electronic(f.parent/'checkpoint')
        d=driver.parse(f.parent/'ref.inp')
        points=r['points']
        rows.append(dict(case='ref/'+r['label'],basis=d['basis'],method=d['method'],grid=d['grid'],
                         phase='SC01-'+str(d['surface_n']) if d['dielectric'] else 'gas',
                         E=points[int(r['label']=='strain')]['E'] if points else None,requests=len(points),
                         distinct=len(set(p['key'] for p in points)),rigid=max(p['rigid'] for p in points),
                         new_scf=energy['ref/'+r['label']]['records'],bytes=sum(y.stat().st_size for y in f.parent.rglob('*') if y.is_file()),geometry_sha256=digest(r.get('off_center',r['x'])),
                         g_cart=r.get('gnorm',r.get('gn')),mass_u=r['m'],protocol=r['protocol'],new=r['attempts'],
                         driver_wall_s=r['seconds'],process_peak_MiB=r['peak_process_KiB']/1024,
                         h=r.get('h'),evidence=str(f.relative_to(raw)),reason=r.get('error'),
                         status='diagnostic' if not r.get('error') else 'failed'))
    csvwrite('Q01_RESULTS.csv',rows)
    csvwrite('Q01_STEPS.csv',scans)
    save_json(out/'Q01_COMPARISONS.json',dict(references=stats,transforms=maps))
    save_json(out/'Q01_ELECTRONIC.json',energy)
if __name__=='__main__':
    stats={};maps={};energy={};rows=[];scans=[]
    process()
    print('calls including original pre-resume',sum(r['new'] for r in rows))
    for n,a in {**stats,**maps}.items():
        print(n,*['%.3g'%a.get(k,-1) for k in ('dH','max_dcm','max_projector','reference_rigid_max','dg','rigid','Richardson_delta')])
