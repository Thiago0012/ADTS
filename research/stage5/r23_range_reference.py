"""Independent reference for range-separated Boys factors; not an SCF engine."""
import math
import json
from scipy.integrate import quad
from scipy.special import gamma, gammainc


def boys(n, t):
    if t == 0.0:
        return 1.0 / (2*n + 1)
    return float(0.5 * gamma(n + 0.5) * gammainc(n + 0.5, t) / t**(n + 0.5))


def lr_boys(n, t, rho, omega):
    """Integral from 0 to lambda of u**(2*n)*exp(-t*u*u) du."""
    if n < 0 or int(n) != n or not all(map(math.isfinite, (t, rho, omega))) or t < 0 or rho <= 0 or omega < 0:
        raise ValueError('Invalid range-separated Boys arguments')
    lam = omega / math.hypot(omega, math.sqrt(rho))
    return lam**(2*n+1) * boys(n, t*lam*lam)


def audit():
    errors = dict(quadrature=0., complement=0., derivative_t=0., derivative_omega=0., omega_zero=0., large_omega=0.)
    cases = 0
    for n in range(7):
        for t in (0., 1e-5, .1, 1., 10., 100.):
            for rho in (.1, 1., 10.):
                for omega in (.01, .25, 1., 10.):
                    lam = omega / math.hypot(omega, math.sqrt(rho))
                    val = lr_boys(n,t,rho,omega)
                    f = lambda u: u**(2*n)*math.exp(-t*u*u)
                    direct = quad(f,0.,lam,epsabs=1e-13,epsrel=1e-13)[0]
                    sr = quad(f,lam,1.,epsabs=1e-13,epsrel=1e-13)[0]
                    errors['quadrature'] = max(errors['quadrature'],abs(val-direct))
                    errors['complement'] = max(errors['complement'],abs(val+sr-boys(n,t)))
                    if t >= .1:
                        h = 1e-4
                        fd = (lr_boys(n,t+h,rho,omega)-lr_boys(n,t-h,rho,omega))/(2*h)
                        errors['derivative_t'] = max(errors['derivative_t'],abs(fd+lr_boys(n+1,t,rho,omega)))
                    h = 1e-6*min(1.,omega)
                    fd = (lr_boys(n,t,rho,omega+h)-lr_boys(n,t,rho,omega-h))/(2*h)
                    analytic = f(lam)*rho/math.hypot(omega,math.sqrt(rho))**3
                    errors['derivative_omega'] = max(errors['derivative_omega'],abs(fd-analytic))
                    errors['omega_zero'] = max(errors['omega_zero'],abs(lr_boys(n,t,rho,0.)))
                    errors['large_omega'] = max(errors['large_omega'],abs(lr_boys(n,t,rho,1e8)-boys(n,t)))
                    cases += 1
    thresholds = dict(quadrature=1e-12, complement=1e-12, derivative_t=1e-8, derivative_omega=1e-7, omega_zero=0., large_omega=1e-12)
    passed = all(errors[k] <= thresholds[k] for k in thresholds)
    return dict(scope='dimensionless scalar Boys factors only; no molecular ERI/gradient/SCF validation', cases=cases, max_absolute_error=errors, thresholds=thresholds, passed=passed)


if __name__ == '__main__':
    result = audit()
    print(json.dumps(result, indent=2))
    raise SystemExit(0 if result['passed'] else 1)
