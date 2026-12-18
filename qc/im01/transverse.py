from candidate import *
import laboratory
laboratory.lab=raw/'torsion'
if __name__=='__main__':
    if not (raw/'torsion/trans_relax/data.json').exists():
        candidate('torsion/trans',2600,'_relax',[raw/'torsion/trans_internal/checkpoint'])
