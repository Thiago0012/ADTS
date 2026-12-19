"""Summarize the audited files only. No electronic calls."""
import csv,json
from pathlib import Path
R=Path(__file__).resolve().parent/'results'
def read(name):
    with (R/(name+'.csv')).open() as f:return list(csv.DictReader(f))
def total(rows,key):return sum(float(r[key]) for r in rows)
A=read('analytical_summary')
M=read('molecular')
T=read('trials')
arms=['Q02','AB','3153','full']
assert len(M)==16 and len(T)==3
certified=[r for r in M if r['local']=='True']
assert all(r['success']=='True' for r in certified)
failures=[(r['case'],r['arm'],r['status']) for r in M if r['local']!='True']
assert failures==[('trans','Q02','budget_exhausted')]
assert all(int(r['false'])==0 for r in A if r['sample']!='training')
def stats(rows):
    ok=all(r['timing']=='complete' for r in rows)
    return dict(Eg=int(total(rows,'calls')),cpu_s=total(rows,'cpu') if ok else None,
                wall_sum_s=total(rows,'seconds') if ok else None,
                peak_KiB=max(int(r['peak_KiB']) for r in rows) if ok else None,
                successes=sum(r['success']=='True' for r in rows))
aggregate={}
for label,subset in [('SC02',['cis','trans']),('gas',['NH3','HCN']),('all',['cis','trans','NH3','HCN'])]:
    z={a:stats([r for r in M if r['case'] in subset and r['arm']==a]) for a in arms}
    for a,d in z.items():
        for k in ['Eg','cpu_s','peak_KiB']:
            if d[k]:d['MR_reduction_pct_'+k]=100*(1-z['full'][k]/d[k])
    aggregate[label]=z
replayed=[line.split()[1] for line in (R/'replay.log').read_text().splitlines() if line.startswith('PASS ')]
assert len(set(replayed))==16
n=aggregate['all']['full']['Eg']
completed=int(total(M,'calls')+total(T,'fresh'))
assert completed+3<=1800 and n==142
diag=[r for r in read('diagnostics') if r['sample']=='reserved']
gates=dict(release='R31.5.3.1',base='e5337268ae31c9f0cc804d23f4cd84bf957b3d1f',
    decision='EXPERIMENTAL_LOCAL_ONLY',default=False,regression_tests=16,
    reserved={r['arm']:{k:int(r[k]) for k in ('success','N','false','calls','censored')} for r in A if r['sample']=='reserved'},
    reserved_MR={k:int(total(diag,k)) for k in ('rejected','probes','corrections','improved','escape')},
    benchmarks=aggregate,censored_cases=failures,certified_max={k:max(float(r[k]) for r in certified) for k in ('grad','MW','dE_Eh','max_delta_cm1')},
    min_overlap=min(float(r['overlap']) for r in certified),replay_verified=sorted(replayed),
    transfer={r['case']:dict(status=r['classification'],grid=350,rank=int(r['rank']),dimension=int(r['dimension']),
            projected_gradient_decrease_pct=100*(1-float(r['observed_fraction']))) for r in T},
    budget=dict(limit=1800,completed_new_Eg=completed,interrupted_in_flight=3,
            archived_centres=3,resume_imports_already_counted=26),
    open=['Global convergence and unresolved soft modes','Full SC02 TS recovery in Si systems',
          'SC02 590 memory refusal in transfer cases','No IRC or mechanism claim','No demonstrated reduction in process peak memory'])
(R/'GATES.json').write_text(json.dumps(gates,indent=2,allow_nan=False)+'\n')
for k in ['reserved_MR','certified_max','min_overlap','budget']:print(k,gates[k])
for l,v in aggregate.items():
    for k,d in v.items():print(l,k,*[round(x,3) if x is not None else None for x in d.values()])
