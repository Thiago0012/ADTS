from candidate import *
import laboratory
# Separate small-molecule queue; the bridge queue owns the main lock.
laboratory.lab=raw/"audit"
if __name__=='__main__':
    for name,tag,cap in [('torsion/trans','_internal',2600),('torsion/cis','_refresh',2800),('transfer/AlOH','_bdf',1800),('transfer/SiH2O','_bdf',2000)]:
        if not (raw/(name+tag)/'data.json').exists():candidate(name,cap,tag)
