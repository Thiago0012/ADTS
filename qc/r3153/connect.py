from candidates import *
g4=raw/'G4_NH3_ADV'
assert read(g4/'result.json')['local']
job('G5_NH3','ADV',['--resume-from',str(g4)])
d=raw/'G5_NH3_ADV'
r=read(d/'result.json')
if r['connected']:
    x,p=ends('NH3')
    m=read(inputs/'G5_NH3/spec.json')
    def match(z):
        m.update(source='pair',product=dict(zip(ids(m),z)))
        return target(m,x,r,np.asarray(r['certificate']['masses_u']))
    checks=dict(expected=match(p),incompatible=match(x))
    save_json(d/'identity.json',checks)
    assert checks['expected']['match'] and not checks['incompatible']['match']
event('G5','G5 NH₃ '+r['status']+' '+str(r['accounting']))
