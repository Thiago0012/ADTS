import numpy as np,json,time
from engine_r5 import scf
from dispersion_r5 import d2
K=627.509474;B=.529177210903;grid=(30,12,24);res={}
els=['O','H','H','O','H','H'];x=np.array([[-1.551007,-.114520,0],[-1.934259,.762503,0],[-.599677,.040712,0],[1.350625,.111469,0],[1.680398,-.373741,-.758561],[1.680398,-.373741,.758561]])/B
for ba in ['sto-3g','6-31g','6-31g(d,p)-6d','6-31+g(d,p)-6d']:
 for me in ['pbe','pbe0']:
  try:
   t=time.time();cfg=dict(name=ba,method=me,grid=grid);a=scf(els[:3],x[:3],**cfg)['E'];b=scf(els[3:],x[3:],**cfg)['E'];c=scf(els,x,**cfg)['E'];ag=scf(els,x,ghost=[0,0,0,1,1,1],**cfg)['E'];bg=scf(els,x,ghost=[1,1,1,0,0,0],**cfg)['E'];unc=(c-a-b)*K;cp=(c-ag-bg)*K;d=(d2(els,x,.75)[0]-d2(els[:3],x[:3],.75)[0]-d2(els[3:],x[3:],.75)[0])*K;row=dict(raw=unc,counterpoise=cp,BSSE=cp-unc,D2_scale075=d,CP_plus_D2=cp+d,ref=-.2177*23.0605478,seconds=time.time()-t)
  except Exception as e:row=dict(error=str(e))
  res[ba+'_'+me]=row;open('cp_R5.json','w').write(json.dumps(res,indent=2));print(ba,me,row,flush=True)
