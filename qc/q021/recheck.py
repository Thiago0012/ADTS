"""Reconstruct complete Q01 stencils without creating electronic points."""
from laboratory import *
from freq_r314 import empirical_from_oracle
def replay(tag,depth):
    base=raw/'G2'/f'{tag}.adts'/'.adts_work'/tag
    pid=read(base/'job.json')['settings']['protocol']
    a=driver.parse(raw/f'G2/{tag}.inp')
    x=np.array(a['geometry'])
    m=np.array([driver.MASS[e] for e in a['elements']])
    records=[]
    class Replay:
        def eg(self,x):
            k=key(pid,x);z=read(base/'checkpoint'/(k+'.json'))
            check=z.pop('checksum')
            assert ident(z)==check and z['key']==k and z['protocol']==pid and np.array_equal(x,z['x'])
            e=z['electronic'];meta=e['eri_meta'];sc=e['scf_control']
            records.append(dict(key=k,sha=check,E=z['E'],g=norm(z['g']),rank=meta['rank'],pivot=ident(meta['pivots']),
                gap=min(sc['orbital_gaps_Eh']),residual=e['residual'],fock=sc['convergence_fock_calls']))
            return z['E'],np.array(z['g'])
    with threadpool_limits(limits=2):
        c=empirical_from_oracle(Replay(),x,m,max_stencils=depth)
    c.update(protocol=pid,records=records)
    save_json(raw/f'G2/{tag}_depth{depth}.json',c)
    print(c['status'],c['gradient_norm'],[(b.get('decision'),b.get('indicator'),b.get('energy_curvature_error')) for b in c['audits']])
    return c
if __name__=='__main__':replay(sys.argv[1],int(sys.argv[2]))
