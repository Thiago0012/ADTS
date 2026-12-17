from qualify import *

def warm(r,ev,x,ch):
    ev(x+.003*ch.Q[:,0].reshape(x.shape))
    ev(x)

if __name__=='__main__':
    examine('warm',inp('NH3','ENGRAD'),warm)
    job('warmR22/H2',inp('H2'),True)
    examine('mesh974',inp('W','ENGRAD').replace('GC2)','GC2-Tight)'),noise)
    s=(raw/'Q01/DFT/run.inp').read_text().replace('GridLebedev','GridLebedev ADTS-SOLV(Water-GC2)')
    p=job('Q01/DW',s.replace(' FREQ ',' OPT ').replace('budget 90','budget 45'))
    if not load(p/'run.json')['exit_code']:
        x=np.array(load(p/'run.adts/run.summary.json')['geometry_bohr'])
        examine('DW',coords(s,x),reference)
        job('map/DW',coords(s,x[P[len(x)]]@rot.T+[1.,2.,3.]).replace('budget 90','budget 32'))
    s=(raw/'Q01/DFT/run.inp').read_text().replace('GridLebedev','GridLebedevTight').replace('budget 90','budget 17')
    x=np.array(load(raw/'Q01/DFT/run.adts/run.summary.json')['geometry_bohr'])
    q=job('map/XT',coords(s,x[P[3]]@rot.T+[1.,2.,3.]))
    if not load(q/'run.json')['exit_code']:
        p=job('Q01/XT',s)
        if not load(p/'run.json')['exit_code']:examine('XT',s,reference)
