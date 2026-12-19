"""Exploratory chemical seed on a displaced HCN geometry; no endpoint claim."""
from jobs3153 import *
from controls import goal
from integrated_r314 import distance,aligned
a=reference('HCN')
c=a['certificate'];m=np.asarray(c['masses_u']);x=np.array(c['geometry_bohr'])
ends=sorted([np.array(a['audit']['endpoints'][j]['verified']) for j in (1,3)],key=lambda y:norm(y[2]-y[0]))
r,p=ends
y=x+.60*(aligned(x,r,m)-x)/distance(x,r,m)
targets=[goal(i+1,3,float(norm(p[i]-p[2]))) for i in (0,1)]
design('G4_goal',['C','N','H'],y,50,tight=False,extra=dict(goals=targets))
job('G4_goal','ADV')
a=read(raw/'G4_goal_ADV/result.json')
event('G4goal','HCN deslocada, meta de troca C–H/N–H. '+str(a['classification'])+' sem IRC novo.')
