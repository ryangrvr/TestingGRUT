"""Test the feedback column of 0f47f396 using an independent linear response.
Requires Python 3, NumPy and SciPy. Run python3 feedback.py for JSON.
"""
import json
from math import exp, log, log2, pi, sqrt
import numpy as np
from scipy.integrate import solve_ivp

LEFT = 45.65065618197941
TEMP_H = 477538.1556657019
DEGREES = 106.75
LUMP = 3.8
Z_END = 2 + 2*sqrt(2)
STARTS = (5, 10, 20, 40, 80, 160, 320, 640)
A = 2.1e-9
FAR = 4.5
TF = 1.e-5


def track(n):
    # Invert e-folds left in w = 1/z. Only used near the pivot.
    w = LEFT-n
    for _ in range(4):
        residual = w-1/Z_END-log((1+1/w)/(1+Z_END))/4-(LEFT-n)
        w -= residual/(1+.25/(w*(w+1)))
    t = w/(w+1)
    r = t/(2*w+1)**2
    return t,t-r,r


TSTAR, _, RSTAR = track(0.)
UNIT = 15*RSTAR/(pi**4*DEGREES*TEMP_H**3)


def matrix(n):
    t,v,r = track(n)
    h = sqrt(t/TSTAR)
    heat = (r/RSTAR)**.25
    k = exp(-n)/h
    visc = (4/3)/TEMP_H*h/heat*k*k
    q = 8*v*r/(t*(1+t))
    a = q*(1/v-1/t-1/(1+t))
    b = q*(1/r-1/t-1/(1+t))
    m = np.array([[-a,-b,0.],[a,b-4,-k],[-k,k/3,-4-visc]])
    norm = UNIT*exp(-3*n)*heat
    shot = LUMP*q*norm
    stress = (8/3)*visc*r*norm
    return m,shot,stress,dict(k=k,k_over_temp=k*h/(TEMP_H*heat),
                              b=b,visc=visc,rate_limit=2*b-4-visc/2)


def initial(n, local=False):
    t,v,r = track(n)
    # The recorded initializer uses K^3. Compare (K H/H*)^3 times heat.
    norm = UNIT*exp(-3*n)*((r/RSTAR)**.25 if local else (TSTAR/t)**1.5)
    return norm*r*np.array([0.,4.,4/3])


def terminal(n):
    if n == 0:
        return np.array([0.,1/RSTAR,0.])
    t,v,r = track(n)
    # dN to fixed TF, with C=v(1+T)^2/(4T^2) conserved, evaluated at C=1.
    def primitive(x):
        d = 1-x
        return 4/(3*d**3)-2/d**2+1/d
    dc = primitive(t)-primitive(TF)
    gr = .25/r - 2*dc/(t*(1+t))
    return np.array([gr+dc/v,gr,0.])


def solve(f, times, y, tol, **kwargs):
    sol = solve_ivp(f,times,y,method="DOP853",rtol=tol,atol=tol*1.e-7,**kwargs)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol.y


def adjoint(stop,tol):
    # Integrate contributions in units of the reference scalar power.
    def rhs(n,y):
        m,s,d,_ = matrix(n)
        w = y[:3]
        return np.array([*(-m.T@w), -s*(w[0]-w[1])**2/A, -d*w[2]**2/A])
    times = [-log(k) for k in STARTS]
    data = solve(rhs,(stop,times[-1]),[*terminal(stop),0.,0.],tol,t_eval=times)
    rows = {}
    for k,n,out in zip(STARTS,times,data.T):
        w = out[:3]
        s,d = out[3:]*A
        seed = w*w@initial(n)
        local_seed = w*w@initial(n,True)
        rows[k] = dict(seed=seed,local_seed=local_seed,shot=s,stress=d,
                       generated=s+d,total=seed+s+d,local_total=local_seed+s+d)
    for k,row in rows.items():
        if k>40:
            row['frac_earlier_noise'] = (row['generated']-rows[40]['generated'])/row['total']
    return rows


def forward(stop, start=40):
    # Independent forward Lyapunov equations, with rescaled covariance.
    n0 = -log(start)
    scale = UNIT*RSTAR
    u = np.array([1.,-1.,0.])
    def rhs(n,y):
        m,s,d,_ = matrix(n)
        c = y.reshape((3,3))
        noise = np.outer(u,u)*s
        noise[2,2] = d
        return (m@c+c@m.T+noise/scale).ravel()
    result = solve(rhs,(n0,stop),np.diag(initial(n0)).ravel()/scale,2.e-11)
    g = terminal(stop)
    return (g@result[:,-1].reshape(3,3)@g)*scale


def check(stop):
    rows = adjoint(stop,2.e-11)
    rough = adjoint(stop,2.e-9)
    err = max(abs(rough[k][kind]/rows[k][kind]-1)
              for k in STARTS for kind in ('total','generated'))
    ref = rows[40]['total']
    fwd = forward(stop)
    return dict(rows=rows,max_relative_change=err,forward_at_40=fwd,
                relative_forward=abs(fwd/ref-1),
                settled=bool(max(abs(rows[k]['total']/ref-1) for k in (20,80))<.10))


def eigen():
    rows = {}
    for k in STARTS:
        m,s,d,meta = matrix(-log(k))
        vals = np.linalg.eigvals(m)
        rows[k] = dict(**meta,roots=[[x.real,x.imag] for x in vals])
    return rows


def departure(t0,y0,extra):
    # T and y avoid subtracting nearly equal densities at y=0.
    def rate(n,state):
        t,y = state
        target = ((1-t)/(1+t))**2
        return -4*t*y, (1-y)*(8*(y+extra*(y-target)**2)/(1+t)-4*y)
    def end(n,state):
        return state[1]-.5
    end.terminal = True
    sol = solve_ivp(rate,(0.,1000.),[t0,y0],method='DOP853',events=end,
                    rtol=2.e-12,atol=1.e-16,dense_output=True,max_step=.4)
    if not sol.success:
        raise RuntimeError(sol.message)
    t,y = sol.y
    c = (1-y)*(1+t)**2/(4*t)
    return dict(T0=t0,y0=y0,extra=extra,initial_rate=rate(0.,[t0,y0])[1],
                y_one=sol.sol(1.)[1],exit=sol.t[-1] if sol.status else None,
                C_drift=np.max(np.abs(c-c[0])))


def memory():
    p = .8
    # With nondegenerate fixed marginals, states differ at most by a phase.
    a,b = sqrt(p),sqrt(1-p)
    ensemble = np.array([[a,0.,0.,b],[a,0.,0.,-b]])
    avg = ensemble.T@ensemble/2
    entropy = -sum(x*log2(x) for x in np.linalg.eigvalsh(avg) if x>0)
    return dict(p=p,minimum_overlap=abs(ensemble[0]@ensemble[1]),
                pure_mutual_info=-2*(p*log2(p)+(1-p)*log2(1-p)),
                maximum_fixed_pair_holevo=entropy)


def main():
    t0 = 55/56
    y0 = ((1-t0)/(1+t0))**2
    hist = [departure(t,y,i) for t,y in
            [(1.,0.),(t0,0.),(t0,y0),(t0,y0*.99)] for i in (0,1)]
    curvature = check(FAR)
    density = check(0.)
    mismatch = abs(curvature['rows'][40]['total']/A-1)
    return dict(controls=hist,instantaneous=eigen(),curvature=curvature,
                radiation_at_crossing=density,memory=memory(),
                relative_reference=mismatch,
                numerical_pass=bool(mismatch<.10 and all(
                    max(res['max_relative_change'],res['relative_forward'])<1.e-4
                    for res in (curvature,density))))


if __name__ == '__main__':
    print(json.dumps(main(),indent=2,allow_nan=False))
