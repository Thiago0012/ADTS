"""Conservative fixed-label identity with a review band for close stationary points."""
import numpy as np
from paths_r7 import distance
from search_r9 import K

def identity(x,c,y,d):
    x=np.asarray(x,float);y=np.asarray(y,float)
    rms,ma=distance(x,y);i,j=np.triu_indices(len(x),1)
    pair=float(np.max(abs(np.linalg.norm(x[i]-x[j],axis=1)-np.linalg.norm(y[i]-y[j],axis=1)),initial=0.))*.529177210903
    de=abs(c['E']-d['E'])*K
    if rms<=.005 and ma<=.015 and pair<=.020 and de<=.020:state='same'
    elif rms>.03 or ma>.08 or pair>.10:state='distinct'
    else:state='ambiguous'
    return dict(state=state,rmsd_A=rms,max_displacement_A=ma,max_pair_delta_A=pair,delta_E_kcal_mol=de)

def same(x,c,y,d):return identity(x,c,y,d)['state']=='same'
