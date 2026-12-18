"""One-step preconditioner from a coarse Hessian. Always recheck on a fresh PES."""
from solv_native import *
from input_r27 import A
for case in sys.argv[1:]:
    source=('continued_' if case=='trans' else '')+f'Q01_{case}_350.json'
    c=json.loads((out/source).read_text())['certificate']
    x=np.array(c['geometry_bohr'])
    q=np.array(c['chart_Q'])
    H=np.array(c['projected_hessian'])
    e=cases(case)[0]
    r=point(raw/'transport',case,e,x,cfg(0,590))
    g=np.array(r['g'])
    dx=-q@np.linalg.solve(H,q.T@g.ravel())
    assert norm(dx)<.005
    y=x+dx.reshape(x.shape)
    src=(here/'inputs/Water_SC02.inp').read_text().split('* xyz')[0]
    budget=40
    text=src.replace('ENGRAD','FREQ').replace('350','590').replace('budget 80',f'budget {budget}')+'* xyz 0 1\n'
    text+=''.join(k+' '+' '.join(format(v,'.17g') for v in row)+'\n' for k,row in zip(e,y*A))+'*\n'
    (here/'inputs'/f'{case}_SC02_590.inp').write_text(text)
    dump(raw/'transport'/(case+'_proposal.json'),dict(source=source,x=x,g590=g,dx=dx,y=y))
