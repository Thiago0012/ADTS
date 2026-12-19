"""Use archived stencils to distinguish finite difference error, extrapolation
and nonlinear trial error. No electronic evaluations."""
from base import *
from freq_r314 import chart
from run import native
from reduced import comparison
def analyze():
    probes=[];trials=[]
    for name in ['SiOH4_590','SiOAl','SiOSi']:
        folder=raw/name
        a=read(folder/(name+'_350.json'))
        m=np.array([native.driver.MASS[e] for e in a['els']])
        x=np.array(a['x']);Q=chart(x,m).Q
        E=a['out']['E'];g=Q.T@np.ravel(a['g'])
        U=[];Y=[]
        for j in range(6 if name=='SiOH4_590' else 1):
            pair=[folder/('p%02d.json'%(2*j+i)) for i in range(2)]
            if not all(p.exists() for p in pair):break
            b,c=map(read,pair)
            assert b['settings']==c['settings']==a['settings']
            assert b['engine']==a['engine']==c['engine']
            h=.003;v=Q.T@(m[:,None]*(np.array(b['x'])-x)).ravel()/h
            assert abs(norm(v)-1)<1e-10
            assert norm(np.asarray(b['x'])+c['x']-2*x)<1e-11
            gv=Q.T@(np.ravel(b['g'])-np.ravel(c['g']))/(2*h)
            de=(b['out']['E']-c['out']['E'])/(2*h)
            d2=(b['out']['E']-2*E+c['out']['E'])/h**2
            U.append(v);Y.append(gv)
            X=np.column_stack(U);D=np.column_stack(Y)
            z=comparison(g,X,D,.08)
            probes.append(dict(case=name,rank=len(U),dim=len(g),dE_dq=de,g_v=g@v,
                 abs_gradient_error=abs(de-g@v),d2E=d2,vHv=v@gv,abs_curvature_error=abs(d2-v@gv),
                 skew=norm(X.T@D-D.T@X),residual0=norm(g),residual_predicted=norm(z['prediction']),
                 outside_unrestricted=z['outside'],predicted_unrestricted=norm(z['unrestricted_prediction'])))
        if (folder/'trial.json').exists():
            trace=read(folder/'trial.json');p=np.array(trace['model']['step'])
            last=read(folder/('p%02d.json'%(len(U)*2)))
            assert norm(np.array(last['x'])-x-(Q@p).reshape(x.shape))<1e-10
            t=X.T@p
            assert norm(X@t-p)<1e-10
            g1=Q.T@np.ravel(last['g']);pred=g+D@t
            actual=norm(g)**2-norm(g1)**2
            gain=norm(g)**2-norm(pred)**2
            row=trace['row']
            assert abs(norm(pred-g1)-row['error'])<1e-9
            row.update(merit_ratio=actual/gain if gain>1e-18 else None,
                       abs_E_error=abs(row['dE']-g@p-.5*p@D@t),observed_fraction=norm(g1)/norm(g))
            trials.append(row)
    table('directional.csv',probes);table('trials.csv',trials)
    for i in trials:print(i['case'],i['rank'],i['observed_fraction'],i['merit_ratio'])
if __name__=='__main__':analyze()
