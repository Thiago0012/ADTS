from reference import *

def planar(r,ev,x,ch):
    unit=np.array([[0.,0.,0.],[1.,0.,0.],[-.5,3**.5/2,0.],[-.5,-3**.5/2,0.]])
    def slope(a):return ev(unit*a)[1]@unit.ravel()
    a=brentq(slope,1.8,2.05,xtol=1e-9)
    r['candidate']=unit*a
    r['gn']=norm(ev(r['candidate'])[1])

def source(name,z):
    return inp(name).split('* xyz')[0]+'* xyz 0 1\n'+''.join(e+' '+' '.join(f'{q:.16g}' for q in line)+'\n' for e,line in zip('NHHH',z*.529177210903))+'*\n'

if __name__=='__main__':
    examine('planar',inp('W','ENGRAD'),planar)
    r=json.loads((raw/'ref/planar/data.json').read_text())
    if r.get('gn',1)<1e-5:
        s=source('W',np.asarray(r['candidate']))
        job('G0/WT_stability',s.replace('FREQ','ENGRAD SCFStability'))
    for n,f in [('Si','Si_HF_590'),('SN2','SN2_HF_974')]:
        s=(here.parent/'sc01/inputs'/(f+'.inp')).read_text().replace('6-31+G(d,p)-6d','STO-3G').replace(' ADTS-SOLV(Water-GC2-Tight)','').replace(' ADTS-SOLV(Water-GC2)','')
        examine(n,s,reference)
