from native_cases import *
sys.path.insert(0,str(root/'research/im01'))
import implicit
def candidate(name,cap=1600,tag='_bdf',extra=()):
    src=raw/name
    prior=read(src/'data.json')
    pol=Policy(**dict(prior['policy'],irc_budget=cap,max_steps=600))
    def act(d,s,x):
        assert s.pid==prior['pid'] and np.array_equal(s.m,prior['m'])
        d['start']=x
        r=execute(s,'optts',x)
        assert np.array_equal(r['x'],prior['result']['x'])
        r.update(implicit.center(s,r['x']))
        d.update(result=r,status=r['status'])
        print('center',r['status'],r['polish'],flush=True)
        if r['status']=='index1':
            b=implicit.connect(s,r['x'])
            r.update(irc=b,status=b['status'])
            d.update(status=b['status'],success=b['status']=='empirical_irc_agreement')
            print('branches',[(t['status'],t['new_calls'],t['accepted']) for t in b['branches']],flush=True)
    return run(name+tag,(src/'job.inp').read_text(),pol,cap,act,[src/'checkpoint',*extra])
if __name__=='__main__':
    for name in sys.argv[1:]:
        if not (raw/(name+'_bdf')/'data.json').exists():candidate(name)
