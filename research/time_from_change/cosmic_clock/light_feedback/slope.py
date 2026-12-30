"""Follow-up on mode preparation. Keep feedback.py in the same folder."""
import json
from math import log, exp, sqrt
import numpy as np
from scipy.optimize import brentq
import feedback as fb

KI = 40
SLICE = -log(KI)


def crossing(d):
    return brentq(lambda n: d-n-.5*log(fb.track(n)[0]/fb.TSTAR),-2.,2.)


def dynamics(n,d):
    m,s,visc,meta = fb.matrix(n)
    e = exp(d)
    # Only k, k^2 and the physical phase space k^3 change at fixed time.
    m[1,2] *= e
    m[2,:2] *= e
    m[2,2] = -4-meta["visc"]*e**2
    return m,s*e**3,visc*e**5


def seed(n,d,local):
    if local:
        return fb.initial(n,True)*exp(3*d)
    # Archive convention uses the mode's crossing temperature as a reference.
    tc,_,rc = fb.track(crossing(d))
    k = exp(d-n)*sqrt(fb.TSTAR/fb.track(n)[0])
    unit = fb.UNIT*(rc/fb.RSTAR)**.25*(tc/fb.TSTAR)**1.5*k**3
    return unit*fb.track(n)[2]*np.array([0.,4.,4/3.])


def backward(n0,d,tol):
    stop = crossing(d)+fb.FAR
    def rhs(n,y):
        m,s,v = dynamics(n,d)
        w = y[:3]
        return np.array([*(-m.T@w),-(s*(w[0]-w[1])**2+v*w[2]**2)/fb.A])
    data = fb.solve(rhs,(stop,n0),[*fb.terminal(stop),0.],tol)[:,-1]
    w,gen = data[:3],data[3]*fb.A
    return dict(generated=gen,total=gen+w*w@seed(n0,d,False),
                local_total=gen+w*w@seed(n0,d,True)),w


def stitch(n1,n2,d,new,weights):
    # Forward covariance to the join. Backward response only after the join.
    a = np.array([1.,-1.,0.])
    scale = fb.UNIT*fb.RSTAR
    def rhs(n,y):
        m,s,v = dynamics(n,d)
        cov = y.reshape(3,3)
        noise = np.outer(a,a)*s
        noise[2,2] = v
        return (m@cov+cov@m.T+noise/scale).ravel()
    y0 = np.diag(seed(n1,d,False)).ravel()/scale
    state = fb.solve(rhs,(n1,n2),y0,2.e-11)[:,-1].reshape(3,3)*scale
    return weights@state@weights + new['generated']


def main():
    rows = {}
    results = {}
    errors = []
    splits = []
    for d in (-1,0,1):
        cross = crossing(d)
        starts = dict(ratio=cross+SLICE,slice=SLICE)
        vals = {}
        weights = {}
        for label,n0 in starts.items():
            val,w = backward(n0,d,2.e-11)
            test,_ = backward(n0,d,2.e-9)
            errors.extend(abs(test[name]/v-1) for name,v in val.items())
            vals[label] = val
            weights[label] = w
        if d:
            early,late = sorted(starts,key=starts.get)
            combined = stitch(starts[early],starts[late],d,vals[late],weights[late])
            splits.append(abs(combined/vals[early]['total']-1))
            vals['split_power'] = combined
        rows[d] = dict(cross=cross,starts=starts,values=vals)
    for label in ('ratio','slice'):
        lo = rows[-1]['values'][label]
        hi = rows[1]['values'][label]
        results[label] = {name:1+.5*log(hi[name]/lo[name]) for name in lo}
    pivot = rows[0]['values']
    dp = abs(pivot['ratio']['total']/pivot['slice']['total']-1)
    ds = abs(results['ratio']['total']-.923676)
    delta = abs(results['ratio']['total']-results['slice']['total'])
    return dict(rows=rows,quotients=results,pivot_error=dp,reference_difference=ds,
                max_split_error=max(splits),max_relative_change=max(errors),
                numerical_pass=bool(ds<.002 and max(dp,*splits,*errors)<1.e-4),
                preparation_sensitive=bool(delta>.003))


if __name__ == '__main__':
    print(json.dumps(main(),indent=2,allow_nan=False))
