from paths import *
from native_dispatch_r314 import export_irc
def export():
    for label in ('G0/base','G2/direct','G2/chain','G3/direct','G3/chain'):
        p=raw/label
        if not (p/'run.adts/run.results/r314/result.json').exists():continue
        a=result(p)
        pid=a['protocol']
        for b in a['irc']['branches']:
            for v in b['path']:
                key=hashlib.sha256(pid.encode()+np.asarray(v['cartesian_bohr'],dtype='<f8').tobytes()).hexdigest()
                cp=read(p/'run.adts/.adts_work/run/checkpoint'/f'{key}.json')
                assert cp['E']==v['E'] and v.get('evaluation_id',key)==key
                v['evaluation_id']=key
        dst=p/'audit'
        export_irc(dst,['N','H','H','H'],a['irc'])
        out=here/'results'
        out.mkdir(exist_ok=True)
        shutil.copyfile(dst/'path_profile.csv',out/('Q02_'+label.replace('/','_')+'_path_profile.csv'))
    for f in sorted(raw.glob('G*/*/run.inp')):
        if 'parser_refusal' in str(f):continue
        d=native.driver.parse(f)
        x=d['geometry']
        f.with_name('seed.xyz').write_text(str(len(x))+'\nAngstrom, geometry from parser\n'+''.join(e+' '+' '.join(f'{v:.17g}' for v in np.array(q)*.529177210903)+'\n' for e,q in zip(d['elements'],x)))
if __name__=='__main__':export()
