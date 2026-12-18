"""Reconcile IRC exits with TS certificates, history and strict SCF paired controls."""
from audit import *
def diagnostics():
    rows={}
    for name,refname in [('cis','review_cis_b2c4969823'),('SiH2O_path','SiH2O_nonplanar')]:
        info={}
        rec=read(raw/refname/('classification.json' if name=='cis' else 'result.json'))
        c=rec['certificate'];pid=c['protocol']
        check(raw/refname/'checkpoint',c,1,pid)
        pkt=read(raw/name/'ts.json')['data']
        assert pkt['protocol']==pid
        info.update(ts_E=c['E'],ts_imag_cm1=c['frequencies_cm1'][0],ts_gradient=c['gradient_norm'],
                    packet_distance=np.linalg.norm(np.array(c['geometry_bohr'])-pkt['x']),ts_confirmed=True,irc_confirmed=False)
        assert info['packet_distance']<1e-9
        diag=read(raw/(name+'_diagnostic')/'diagnosis.json')
        control=read(raw/(name+'_overlap')/'control.json')
        assert [row['converged'] for row in control['tests']]==[False,True,True]
        assert abs(control['tests'][1]['E']-control['tests'][2]['E'])<1e-10
        for ident in (name,name+'_restart',name+'_diagnostic'):
            p=raw/ident
            assert read(p/'policy.json')['pid']==pid
            ev=[json.loads(line) for line in open(p/'run.logs/events.jsonl')]
            end=ev[-1];key=end['evaluation_id']
            assert end['event']=='SCF_ITERATION' and end['data']['iteration']==160 and end['data']['residual']>=1.e-11
            assert key==control['key'] and not (p/'checkpoint'/(key+'.json')).exists()
            reused=sum(t['event']=='CHECKPOINT_REUSED' for t in ev)
            info[ident]=dict(residual=end['data']['residual'],cycles=end['data']['iteration'],key=key,reused=reused)
            if ident!=name:
                assert reused==len([f for f in (raw/name/'checkpoint').glob('*.json') if '.scf.' not in f.name])
        info.update(control=control,last_cycle=diag[-1])
        rows[name]=info
    save_json(out/'IM01W_SCF.json',rows)
    return rows
if __name__=='__main__':diagnostics()
