from jobs3153 import *
from generation import *
def ends(case):
    a=reference(case)
    return [np.asarray(a['audit']['endpoints'][i]['verified']) for i in (1,3)]
def prepare():
    x,p=ends('trans')
    for route in ('short','long','cartesian'):
        design('G4_'+route,['O','O','H','H'],x,118,extra=dict(source='pair',route=route,
               product={str(i+1):row for i,row in enumerate(p)},torsion=['3','1','2','4']))
    x,p=ends('NH3')
    for tag,task,cap in [('G4_NH3','OptTS',115),('G5_NH3','OptTS Freq IRC',675)]:
        design(tag,['N','H','H','H'],x,cap,tight=False,extra=dict(source='reactant'),task=task)
if __name__=='__main__':
    prepare()
    for case in sys.argv[1:]:
        job('G4_'+case,'ADV')
        t=read(raw/f'G4_{case}_ADV/timing.json')
        event('G4_'+case,f"G4 {case} {t['status']} em {t['Egs']} E/g. Sem inferir conexão.")
