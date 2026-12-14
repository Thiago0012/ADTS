"""Cross-model comparison for labelled nuclei. Does not certify IRC.
No automatic merging of atom permutations, mirror images, or different states.
"""
import numpy as np

def align(a,b,m):
 a=np.asarray(a,float);b=np.asarray(b,float);m=np.asarray(m,float);a=a-np.average(a,axis=0,weights=m);b=b-np.average(b,axis=0,weights=m);u,s,vt=np.linalg.svd((b*m[:,None]).T@a);d=np.eye(3);d[-1,-1]=np.linalg.det(u@vt);q=u@d@vt;return a,b@q,q

def match(a,b,m):
 a,b,q=align(a,b,m);delta=np.linalg.norm(a-b,axis=1);da=np.linalg.norm(a[:,None]-a[None,:],axis=-1);db=np.linalg.norm(b[:,None]-b[None,:],axis=-1)
 return dict(rmsd_A=float(np.sqrt(np.mean(delta**2))*.529177210903),max_A=float(delta.max()*.529177210903),max_internal_distance_A=float(np.max(abs(da-db))*.529177210903)),q

def compare(ts_a,ts_b,m,ends_a=None,ends_b=None,geom_tol_A=.1,mode_tol=.9,endpoint_tol_A=.15):
 """ts dictionaries: elements, charge, mult, x (bohr), classification, mode.
 ends: two same-protocol, minimum-certified optimizations from signed displacements.
 """
 for k in ('elements','charge','mult'):
  if ts_a[k]!=ts_b[k]:raise ValueError('Different labels/composition/electronic multiplicity: '+k)
 m=np.asarray(m,float);a=np.asarray(ts_a['x']);b=np.asarray(ts_b['x']);g,q=match(a,b,m);va=np.asarray(ts_a['mode'])*np.sqrt(m)[:,None];vb=(np.asarray(ts_b['mode'])@q)*np.sqrt(m)[:,None];overlap=float(np.clip(abs(np.sum(va*vb))/(np.linalg.norm(va)*np.linalg.norm(vb)),0.,1.))
 station=all(t['classification']['kind']=='index1' and t['classification']['gradient_norm']<=1e-5 for t in (ts_a,ts_b));candidate=station and g['rmsd_A']<=geom_tol_A and overlap>=mode_tol
 out=dict(geometry=g,imaginary_mode_overlap=overlap,stationary_index1=station,candidate_equivalent=bool(candidate),scope='fixed atom order; local saddle/mode and optional displaced-minimum correspondence, not IRC')
 if ends_a is not None and ends_b is not None:
  if len(ends_a)!=2 or len(ends_b)!=2:raise ValueError('Require two endpoints per model')
  pairs=[]
  for order in ((0,1),(1,0)):
   d=[match(ends_a[i]['x'],ends_b[j]['x'],m)[0] for i,j in enumerate(order)];pairs.append((max(v['rmsd_A'] for v in d),order,d))
  _,order,d=min(pairs,key=lambda a:a[0]);valid=all(t['classification']['kind']=='minimum' for t in [*ends_a,*ends_b]);distinct=all(match(es[0]['x'],es[1]['x'],m)[0]['rmsd_A']>.03 for es in (ends_a,ends_b));out.update(endpoint_mapping=list(order),endpoint_geometry=d,endpoint_minima=valid,distinct_labelled_endpoints=distinct,displaced_minimum_correspondence=bool(candidate and valid and distinct and max(v['rmsd_A'] for v in d)<=endpoint_tol_A),barriers_A_kcal=[(ts_a['classification']['E']-v['classification']['E'])*627.509474 for v in ends_a],barriers_B_kcal=[(ts_b['classification']['E']-ends_b[j]['classification']['E'])*627.509474 for j in order]);out['barrier_difference_kcal']=[b-a for a,b in zip(out['barriers_A_kcal'],out['barriers_B_kcal'])]
 return out
