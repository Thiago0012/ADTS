import bootstrap_r12
import qualify_r27 as q
from contract_r28 import parse,validate_gradient
from energy_r28 import gradient,specification
from basis_r7 import Z
def checked(els,x,**kw):
    r,g=gradient(els,x,**kw);spec=specification(kw['method'],kw['ax'],kw['dispersion'],kw['dispersion_s6'],kw['dispersion_atm'],kw['omega']);validate_gradient(r,g,x.shape,sum(Z[e] for e in els)-kw['charge'],spec);return r,g
if __name__=='__main__':
    q.parse=parse;q.gradient=checked
    try:raise SystemExit(q.main())
    except (ValueError,RuntimeError,OSError,MemoryError,IndexError,TypeError) as e:
        print('ADTS QUALIFICATION NOT COMPLETED: '+str(e));raise SystemExit(2)
