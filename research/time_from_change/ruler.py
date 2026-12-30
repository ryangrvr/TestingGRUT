"""RULER_SPEC. Taylor propagation, direct checks and a frozen score."""
import math
import sys
import json
import numpy as np
import mpmath as mp
from scipy.linalg import expm
from scipy.sparse.linalg import expm_multiply
from scipy.optimize import brentq

from clock import X, J
from relay import chain
from ports import build, incoming, direct_prob
from run import HERE,table
from score import stats

XS = [.001,.002,.01,.02,.05,.1,.2,.4]
EPS = [.03,.1,.3,.7]
ORDER = 100


def coefficients(kind,e,speed):
    """Return ordinary Taylor coefficients of (x,p,b) with 50-digit arithmetic."""
    h,q,j0 = chain(4,0,0)
    # Nearest-neighbor rates of the comparator are read off the absolute hops.
    A = mp.matrix(abs(h).tolist())
    Gen = A-mp.diag([sum(A[i,j] for i in range(6)) for j in range(6)])
    M = mp.diag([int(v==1) for v in q])
    d = mp.sqrt(2)*mp.mpf(str(e))
    init = mp.eye(6)[:,j0]
    ans = np.zeros((3, ORDER+1))
    if kind=='M':
        # Characteristic function R+i*2d*I of the random time in storage.
        pop = re = init
        im = mp.zeros(6,1)
        for n in range(ORDER+1):
            ans[:,n] = [sum(pop[1:]),pop[5],(pop[5]-re[5])/4]
            f = mp.mpf(speed)/(n+1)
            pop,re,im = (f*Gen*pop, f*(Gen*re-4*d*d*M*im), f*(Gen*im+M*re))
    else:
        # Strip (-i)^n, so amplitude coefficients are real. Only one
        # configuration is fully to the right. Its odd port is a difference.
        assert q.tolist()==[0,1,1,1,1,2]
        v = [init]
        H = (-A+d*M)*speed
        for n in range(1,ORDER+1):
            v.append((H*v[-1])/n)
        # Bipartite position graph on a clean path. For the other sign of d
        # amplitudes are conjugated, with a parity sign (+ on the final site).
        for n in range(0,ORDER+1,2):
            x = p = b = mp.mpf('0')
            for k in range(n+1):
                z = (-1)**(k+n//2)
                x += z*sum(v[k][i]*v[n-k][i] for i in range(1,6))
                term = z*v[k][5]*v[n-k][5]
                p += term
                if k%2:
                    b += term/2
            ans[:,n] = [x,p,b]
    return ans


def direct(kind,e,t):
    if kind=='C':
        H,q,start = build(4,0.,0,e,False)
        psi = expm_multiply(-1j*t*H,incoming(0,len(q),start))
        return np.array([a[0] for a in direct_prob(psi,q)])
    # Position-conditioned density matrix of a relative two-level clock.
    # In storage the angle advances, elsewhere it freezes in this frame.
    h,q,start = chain(4,0.,0)
    gen = abs(h)-np.diag(abs(h).sum(0))
    unitary = -1j*J*e*(np.kron(X,np.eye(2))-np.kron(np.eye(2),X))
    L = np.kron(gen,np.eye(4))+np.kron(np.diag(q==1),unitary)
    rho = (expm(t*L)[:,4*start]).reshape(6,2,2)
    pop = np.trace(rho,axis1=1,axis2=2)
    return np.array([sum(pop[q>0]),sum(pop[q==2]),rho[5,1,1]/2]).real


def values(coef,speed):
    # Locate the first crossing. Only x is used for staging.
    def state(t):
        return np.polynomial.polynomial.polyval(t,coef.T)
    times = np.arange(0,201)/(100*speed)
    f = state(times)[0]
    out = {}
    for x in XS:
        i = np.flatnonzero(f>=x)[0]
        assert i>0 and np.all(np.diff(f[:i+1])>0)
        t = brentq(lambda t:state(t)[0]-x,times[i-1],times[i],xtol=2e-16)
        out[x] = (t,state(t))
    return out


def run():
    mp.mp.dps=50
    data,checks = [],[]
    for kind in ['C','M']:
        for e in [0.]+EPS:
            k = coefficients(kind,e,1)
            vals = values(k,1)
            re = values(coefficients(kind,e,7),7)
            powers = [2,8,10] if kind=='C' else [1,4,6]
            target = np.array([1,1/144,e*e/400] if kind=='C' else [1,1/12,e*e/30])
            lead = k[np.arange(3),powers]
            checks.append(dict(kind=kind,eps=e,coefficients=lead.tolist(),
                low=max(float(np.max(abs(k[i,:p]))) for i,p in enumerate(powers)),
                rel=max(abs(lead-target)/np.where(target==0,1,target)),
                rescale=max(max(abs(vals[x][1]-re[x][1])) for x in XS),
                rescale_time=max(abs(vals[x][0]-7*re[x][0]) for x in XS),
                direct=max(max(abs(direct(kind,e,vals[x][0])-vals[x][1])) for x in XS if x>=.05),
                truncation=max(max(abs(np.polynomial.polynomial.polyval(vals[x][0],k[:,:80].T)-vals[x][1])) for x in XS),
                no_signal=max(y[2] for _,y in vals.values()) if e==0 else 0.))
            if e==0:
                continue
            for x,(t,(_,p,b)) in vals.items():
                data.append(dict(kind=kind,eps=e,x=x,staging_time=t,p=p,b=b,r=b/p,
                    flipped=.001+.998*b/p,expected_trials_per_side=1/b))
    table('ruler.csv',data)
    (HERE/'ruler_checks.json').write_text(json.dumps(dict(mpmath=mp.__version__,rows=checks),
                                    allow_nan=False,indent=2)+chr(10))


def score():
    with (HERE/'ruler.csv').open() as f:
        import csv
        data = {(r['kind'],float(r['eps']),float(r['x'])):r for r in csv.DictReader(f)}
    check = json.loads((HERE/'ruler_checks.json').read_text())['rows']
    assert len(data)==64 and len(check)==10
    fields = ['low','rel','rescale','rescale_time','direct','truncation','no_signal']
    errs = {k:max(r[k] for r in check) for k in fields}
    assert all(math.isfinite(e) for e in errs.values())
    verified = errs['rel']<1e-9 and max(e for k,e in errs.items() if k!='rel')<1e-12
    output = dict(checks='pass' if verified else 'blocked',errors=errs)
    for kind,target in [('C',2.),('M',4.)]:
        out = {}
        for x in [.001,.01,.05,.1,.2]:
            a = [data[kind,e,x] for e in EPS]
            b = [data[kind,e,2*x] for e in EPS]
            def ratios(k):
                return [float(v[k])/float(u[k]) for u,v in zip(a,b)]
            r = ratios('r')
            level = {.001:.01,.05:.10}.get(x)
            verdict = 'descriptive' if not level else (
                    'pass' if max(abs(v/target-1) for v in r)<=level else 'fail')
            out[str(x)] = dict(ratios=r, background=ratios('flipped'),
                   expected_trials=stats([float(u['expected_trials_per_side']) for u in a]),
                   verdict=verdict if verified else 'blocked')
        out['background_rejects_at_0.001'] = all(abs(v/target-1)>.01 for v in out['0.001']['background'])
        output[kind] = out
    (HERE/'ruler_score.json').write_text(json.dumps(output,allow_nan=False,indent=2)+chr(10))
    print(output['checks'],errs)
    for kind in ['C','M']:
        for k,r in output[kind].items():
            if isinstance(r,dict):
                print(kind,k,r['verdict'],stats(r['ratios']),stats(r['background']),r['expected_trials'])


if __name__=='__main__':
    if sys.argv[1:]==['run']:
        run()
    elif sys.argv[1:]==['score']:
        score()
    else:
        raise SystemExit('Run python ruler.py run or python ruler.py score')
