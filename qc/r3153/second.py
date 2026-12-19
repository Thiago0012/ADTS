"""Additional path only if recovered quota permits. Do not exceed worst-case balance."""
from candidates import *
assert read(raw/'G4_long_ADV/result.json')['local']
spec=read(inputs/'G4_long/spec.json')
x,p=ends('trans')
used=sum(read(p)['Egs'] for p in raw.glob('*/timing.json'))
reserve=sum(v for k,v in dict(SiOH4=104,sc02_cis=48,SiH2O=52,SN2=108,SiOH4W=10).items() if not (raw/('G3_'+k+'_ADV')/'timing.json').exists())
cap=min(1280,3500-used-reserve-20)
assert cap>=1100,(used,reserve,cap)
spec['budget']=cap
design('G5_long',['O','O','H','H'],x,cap,extra=spec,task='OptTS Freq IRC')
job('G5_long','ADV',['--resume-from',str(raw/'G4_long_ADV')])
r=read(raw/'G5_long_ADV/result.json')
event('G5long','G5 H₂O₂ cis '+r['classification']+' '+str(r['accounting']))
