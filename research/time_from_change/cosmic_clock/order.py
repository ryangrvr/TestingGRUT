"""Canonical perturbations for the order-law background, plus holder counts.
Run python3 order.py. Inputs are the four 'steps' entries at commit 68059d70.
"""
from itertools import permutations
from math import exp, log, sqrt, comb
import json

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

PIVOTS = {(2,1):55.8966430848891, (3,1):55.95754064694857,
          (2,0):57.89528353855897, (3,0):56.96668509696565}
TOL = 1.e-5


def counts():
    # The holder's availability is a separate physical assumption.
    # Use disjoint roles, distinct participants, ordered assignments.
    cases = []
    for m in (5,8,12):
        for j in range(m+1):
            pair, any_h, marked, blank = 0,0,0,0
            for a,b in permutations(range(m),2):
                pair += int(max(a,b)<j)
            for a,b,c in permutations(range(m),3):
                if max(a,b)<j:
                    any_h += 1
                    marked += int(c<j)
                    blank += int(c>=j)
            assert pair == j*(j-1)
            assert any_h == pair*(m-2) == marked+blank
            assert marked == 6*comb(j,3)
            assert blank == pair*(m-j)
            cases.append([m,j,any_h,marked,blank])
    return cases


def bg(p,s):
    # N here increases from zero at the pivot. x = N_pole - N.
    x0 = PIVOTS[p,s]
    q = 1/(p-1)
    def shape(x):
        return s+x**(-q)
    def eps(x):
        return q/(2*x*(1+s*x**q))
    def at(N):
        x = x0-N
        e = eps(x)
        return sqrt(shape(x0)/shape(x)), e, (q+1)/x-2*e
    end = brentq(lambda x: eps(x)-1.,1e-6,x0)
    radiation = brentq(lambda x: eps(x)-2.,1e-6,end)
    approx = dict(ns=1-(q+1)/x0, r=16*eps(x0), alpha=-(q+1)/x0**2,
                  diagnostic=1/(q+1))
    return at, dict(p=p,s=s,to_pole=x0,to_end=x0-end,end_to_pole=end,
                    eps_two_to_pole=radiation,leading=approx)


def powers(at, logk, inside, stop=1e-6):
    # M_pl=1, a*=H*=1. Evolve the two physical amplitudes directly.
    def crossing(ratio):
        return brentq(lambda N: logk-N-log(at(N)[0])-log(ratio),-15.,25.)
    start, finish = crossing(inside), crossing(stop)
    _,e,eta = at(start)
    # Positive-frequency plane wave for the two canonical variables.
    # R and T contain k and a factor sqrt(2k), with constants restored below.
    T = exp(logk-start)
    R = T/sqrt(e)
    y0 = np.array((R,(-1-eta/2-1j*inside)*R, T,(-1-1j*inside)*T))
    def slopes(N,y):
        H,e,eta = at(N)
        z2 = (exp(logk-N)/H)**2
        a,b,c,d = y
        return (b,-(3-e+eta)*b-z2*a, d,-(3-e)*d-z2*c)
    sol = solve_ivp(slopes,(start,finish),y0,method='DOP853',
                    atol=1e-12,rtol=2e-11,t_eval=[finish])
    if not sol.success:
        raise RuntimeError(sol.message)
    R,_,T,_ = sol.y[:,0]
    return float(abs(R)**2/(8*np.pi**2)),float(2*abs(T)**2/np.pi**2)


def spectrum(at, inside, step, cache):
    modes = []
    for j in range(-2,3):
        key = inside,j*step
        if key not in cache:
            cache[key] = powers(at,j*step,inside)
        modes.append(cache[key])
    a,b,c,d,e = [log(scalar) for scalar,_ in modes]
    slope = (a-8*b+8*d-e)/(12*step)
    running = (-a+16*b-30*c+16*d-e)/(12*step**2)
    return dict(inside=inside,spacing=step,ns=1+slope,alpha=running,
                r=modes[2][1]/modes[2][0],diagnostic=-running/slope**2,
                modes=modes)


def err(a,b):
    return max(abs(a[k]-b[k]) for k in ['ns','alpha','r'])


def test(at,info):
    cache = {}
    rows = [spectrum(at,c,h,cache) for c,h in
            [(100,.25),(250,.25),(500,.25),(500,.125)]]
    checks = dict(start=err(rows[1],rows[2]),spacing=err(rows[2],rows[3]))
    if 'exact' in info:
        checks['benchmark'] = max(err(row,info['exact']) for row in rows)
    return dict(**info,results=rows,errors=checks,ok=max(checks.values())<TOL)


if __name__ == '__main__':
    e = .01
    control = test(lambda N:(exp(-e*N),e,0.),
                   dict(exact=dict(ns=1-2*e/(1-e),r=16*e,alpha=0.)))
    trials = [test(*bg(p,s)) for p,s in PIVOTS]
    print(json.dumps(dict(control=control,trials=trials,
          count_columns=['capacity','organized','available','enabled','empty'],
          counts=counts()),indent=2,allow_nan=False))
