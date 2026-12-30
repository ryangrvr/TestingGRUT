"""Independent background checks for TRANSFER_SPEC.md. Run python3 transfer.py."""
import cmath
import json
from math import exp, log, log1p, sqrt

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

Z_END = 2+2*sqrt(2)
TOL = 1.e-7


def crossing(p, s, epsilon):
    q = 1/(p-1)
    return brentq(lambda x: 2*epsilon*x*(1+s*x**q)-q, 0., 1., xtol=1.e-15)


def original():
    rows = []
    for p in (2,3):
        for s in (0,1):
            width = crossing(p,s,1.8)-crossing(p,s,2.2)
            bound = 5/(99*(p-1))
            assert 0 < width <= bound + 1.e-13
            rows.append(dict(p=p,s=s,width=width,bound=bound))
    return rows


def time(z):
    return 1/Z_END - 1/z + (log1p(z)-log1p(Z_END))/4


def exact(n):
    z = exp(brentq(lambda w: time(exp(w))-n, log(.01), log(1.e26), xtol=1.e-15))
    return 1/(1+z), (z/(z+2))**2


def flow(n, state):
    # v and r are densities in units of initial vacuum density.
    # Q = 8 v y/(1+v+r) is the transfer per e-fold from v to r.
    v, r = np.exp(state)
    t = v+r
    return -8*(r/t)/(1+t), 8*(v/t)/(1+t)-4


def fluids():
    z = .02
    t0, y0 = 1/(1+z), (z/(z+2))**2
    l0 = np.log([t0*(1-y0),t0*y0])
    start = time(z)
    samples = np.unique(np.r_[np.linspace(start,12.,1301),0.,12.])
    sol = solve_ivp(flow, (start,12.), l0, t_eval=samples, dense_output=True,
                    method='DOP853', rtol=2.e-13, atol=2.e-15, max_step=.1)
    assert sol.success
    v,r = np.exp(sol.y)
    t = v+r
    ref,y = np.array([exact(n) for n in samples]).T
    dv,dr = flow(0., sol.y)
    error = dict(total=float(max(abs(t/ref-1))),
                 vacuum_share=float(max(abs(v/t-(1-y)))),
                 radiation_share=float(max(abs(r/t-y))),
                 continuity=float(max(abs((v*dv+r*dr+4*r)/t))))
    assert np.all(-v*dv >= 0)
    def read(n):
        a,b = np.exp(sol.sol(n))
        return float(a+b),float(b/(a+b))
    half = brentq(lambda n: read(n)[1]-.5,-1.,1.)
    hot = brentq(lambda n: read(n)[1]-.99,0.,4.)
    late = float(exp(48.)*r[-1]/read(half)[0])
    expected = exp(2*(sqrt(2)-1))
    error.update(half_time=abs(half),late=abs(late-expected))
    assert max(error.values()) < TOL
    return dict(samples=len(samples),errors=error,nonnegative_transfer=True,
                e_folds_to_99=hot-half,late_ratio=late,expected=expected)


def potential(phi):
    # H_i = reduced Planck mass = 1. One rolling field, no particles.
    x = cmath.exp(phi)
    h = cmath.exp(-cmath.asinh(x))
    return h*h*(3-2*x*x/(1+x*x))


def scalar():
    rows = []
    for z in (.02,1.,Z_END,100.,1.e6):
        t,u = 1/(1+z),z/(z+2)
        phi = log(.5*z/sqrt(1+z))
        v = potential(phi).real
        slope = potential(phi+1.e-20j).imag/1.e-20
        speed = 2*u
        accel = 4*u*u*(1-u*u)
        energy = abs((speed**2/2 + v/t)/3-1)
        kg = abs(accel+(3-2*u*u)*speed+slope/t)
        ca2 = (1-32*t/(1+t)**3)/3
        assert max(energy,kg)<TOL
        if z<=Z_END:
            assert ca2<0
        rows.append(dict(z=z,epsilon=2*u*u,barotropic_ca2=ca2,
                         scalar_energy_error=energy,scalar_motion_error=kg))
    return rows


if __name__ == '__main__':
    print(json.dumps(dict(original=original(),transfer=fluids(),scalar=scalar()),
                     indent=2,allow_nan=False))
