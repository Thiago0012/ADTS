"""R30 preflight with R31.2 E/g evaluator."""
import qualify_r30 as base
from energy_r312 import gradient
from functools import partial
if __name__=='__main__':raise SystemExit(base.main(partial(base.run,gradient_fn=gradient,schema='adts-r312-grid-qualification')))
