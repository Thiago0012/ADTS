"""Offline audit of unrounded samples, electronic metrics and spectra."""
from paths import *
from search_r9 import ident
from collections import Counter
from native_dispatch_r314 import fingerprint
import platform,scipy,numba
out=here/'results'
def fingerprint_point(pid,x):
    return hashlib.sha256(pid.encode()+np.asarray(x,dtype='<f8').tobytes()).hexdigest()
def same_geometry(c,base):
    assert c['geometry_bohr']==base['geometry_bohr']
    Q=np.array(c['chart_Q']);B=np.array(base['chart_Q'])
    T=B.T@(np.repeat(base['masses_u'],3)[:,None]*Q)
    A=T@np.array(c['projected_hessian'])@T.T
    D=np.array(base['projected_hessian'])
    _,L=np.linalg.eigh(A);_,R=np.linalg.eigh(D)
    err=max(norm(L[:,i:j]@L[:,i:j].T-R[:,i:j]@R[:,i:j].T,2) for i,j in base['mode_clusters'])
    return dict(dH=norm(A-D,2),projector=err,**match(c,base))
def audit():
    checks=Counter();sets={};same={}
    for f in sorted(raw.rglob('run.results/manifest.json')):
        for item in read(f)['files']:
            p=f.parent/item['path']
            if not p.exists():p=f.parent.parent/item['path']
            assert sha(p)==item['sha256'] and p.stat().st_size==item['bytes'],p
            checks['manifest_entries']+=1
        checks['manifests']+=1
    for f in sorted([*raw.glob('*/*/run.adts/run.summary.json'),*raw.glob('ref/*/data.json')]):
        s=read(f);ref=f.name=='data.json'
        p=f.parent if ref else f.parents[1]
        label=p.relative_to(raw).as_posix()
        pid=s.get('protocol')
        d=p/'checkpoint' if ref else p/'run.adts/.adts_work/run/checkpoint'
        m=s.get('m' if ref else 'masses_amu')
        rows=[];pts={};rigid=[];span=[]
        for t in sorted(d.glob('*.json')):
            q=read(t);cs=q.pop('checksum')
            assert ident(q)==cs and t.name.startswith(q['key']) and pid==q['protocol'],t
            checks['checkpoints']+=1
            if t.name.endswith('.scf.json'):continue
            key=fingerprint_point(pid,q['x'])
            assert key==q['key']
            x=np.array(q['x'])
            ch=chart(x,m)
            rigid.append(norm(ch.rigid.T@(np.array(q['g']).ravel()/ch.scale)))
            e=q['electronic'];rows.append(e);pts[key]=q
            if e.get('molecular_frame'):
                group=x[e['molecular_frame']['group']]
                span.append(np.linalg.svd(group-group.mean(axis=0),compute_uv=False)[1])
        def point(a):
            key=fingerprint_point(pid,a['x'])
            if key in s.get('replayed',[]):
                q=read(next(raw.glob('ref/Si*/checkpoint/'+key+'.json')))
                assert q['protocol']==pid
            else:q=pts[key]
            assert all(a[k]==q[k] for k in ('x','E','g'))
            checks['matched_samples']+=1
        def certificate(c):
            assert spectrum_ok(c) and c['gradient_norm']<=1e-5 and c['unresolved']==0
            assert c.get('protocol',pid)==pid
            assert max(c[k] for k in ['relative_residual','rigid_leakage','metric_error','orthogonality_error'])<1e-10
            for a in c['samples']:point(a)
            checks['spectra']+=1
        if ref:
            for a in s['points']:point(a)
            for key in s.get('replayed',[]):
                q=read(next(raw.glob('ref/Si*/checkpoint/'+key+'.json')))
                assert q['protocol']==pid and fingerprint_point(pid,q['x'])==key
                checks['reused_electronic_keys']+=1
            if s.get('certificate'):certificate(s['certificate'])
            for a in s.get('policies',{}).values():
                if a['success']:certificate(a['certificate'])
        elif (p/'run.adts/run.results/r314/result.json').exists():
            r=result(p)
            if r.get('certificate') and r['certificate'].get('kind') in ('minimum','index1','higher_index'):
                certificate(r['certificate'])
                if label in ('G0/freq','G0/base','G2/direct','G3/direct'):
                    same[label]=same_geometry(r['certificate'],cert('WT' if label.startswith('G3') else 'TS'))
            for b in r.get('irc',{}).get('branches',[]):
                if b.get('endpoint'):certificate(b['endpoint'])
                for a in b['path']:
                    q=pts[fingerprint_point(pid,a['cartesian_bohr'])]
                    assert q['E']==a['E'] and abs(norm(q['g'])-a['stationarity_norm'])<=1.e-12
                    checks['path_points']+=1
        if not rows:continue
        ctl=[e['scf_control'] for e in rows]
        solvent=[e['solvent_meta'] for e in rows if e.get('solvent_meta')]
        frames=set(json.dumps(e.get('molecular_frame'),sort_keys=True) for e in rows)
        a=sets[label]=dict(records=len(rows),protocol=pid,rigid=max(rigid),max_residual=max(e['residual'] for e in rows),
          gap_min=min(min(t['orbital_gaps_Eh']) for t in ctl),occupations=sorted(set((e['na'],e['nb']) for e in rows)),
          min_projection=min((t['projection_min'] for t in ctl if t.get('projection_min') is not None),default=None),
          density_trace_max_error=max(abs(e['density_trace']-e['electrons']) for e in rows),
          ranks=sorted(set(e['eri_meta']['rank'] for e in rows)),pivot_orders=len(set(tuple(e['eri_meta']['pivots']) for e in rows)),
          guesses=dict(Counter(t['guess'] for t in ctl)),iterations=sum(e['iterations'] for e in rows),
          fock=sum(t['convergence_fock_calls'] for t in ctl),stability_fock=sum(t['stability_fock_calls'] for t in ctl),
          frames=sorted(frames),H_span2_min_bohr=min(span,default=None),
          surface_residual=max((t['surface_residual'] for t in solvent),default=None))
        a['passed']=bool(a['max_residual']<1e-8 and a['rigid']<=1e-7 and a['gap_min']>0 and
                         len(a['occupations'])==1 and len(frames)==1 and (not span or min(span)>.35))
        print(label,len(rows),a['passed'],flush=True)
    report=dict(electronic=sets,same_geometry=same,checks=dict(checks),fingerprint=fingerprint(),
         python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,numba=numba.__version__,
         affinity=sorted(os.sched_getaffinity(0)))
    save_json(out/'Q02_AUDIT.json',report)
    return report
if __name__=='__main__':audit()
