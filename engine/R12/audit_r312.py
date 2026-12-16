"""R30 audit with R31.2 E/g evaluator."""
import audit_r30 as base
from energy_r312 import scf,gradient
from functools import partial
import signal
if __name__=='__main__':
    signal.signal(signal.SIGTERM,lambda *args: (_ for _ in ()).throw(KeyboardInterrupt('SIGTERM')))
    try:raise SystemExit(base.main(partial(base.run,scf_fn=scf,gradient_fn=gradient,schema='adts-r312-audit-v1')))
    except (ValueError,RuntimeError,OSError,MemoryError,KeyboardInterrupt) as e:print('ADTS AUDIT NOT COMPLETED:',e);raise SystemExit(2)
