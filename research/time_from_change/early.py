"""Last test. First-stage clock comparison on independent, terminal reads."""
import csv
import json
import sys
import math
import numpy as np
from scipy.linalg import expm
from scipy.sparse.linalg import expm_multiply
from scipy.optimize import brentq
from clock import J,X
from relay import chain
from ports import build,incoming,direct_prob
from run import HERE,table

OFFSETS = [.45,.55,.65]


def devices(kind,eps):
    h,q,start = chain(4,0.,0)
    G = abs(h)-np.diag(abs(h).sum(axis=0))
    mark = np.diag(q==1)
    first = np.eye(len(q))[start]
    if kind=='C':
        H,order,init = build(4,0.,0,eps,False)
        v = incoming(0,len(order),init)

        def direct(t):
            state = expm_multiply(-1j*t*H,v)
            x,p,b = direct_prob(state,order)
            # Project only the stored active tag with the adjacent reference.
            z = state.reshape(len(q),4,2,2,2)[order==1,1]
            odd = (z[:,0,1,:]-z[:,1,0,:])/np.sqrt(2)
            return np.array([x[0],x[0]-p[0],np.vdot(odd,odd).real,b[0]])
        def reduced(t):
            a,b = [expm(-1j*t*(h+s*J*eps*mark))@first for s in [1,-1]]
            pop = (abs(a)**2+abs(b)**2)/2
            odd = abs(a-b)**2/8
            return pop,odd
    else:
        L = np.kron(G,np.eye(4)) - 1j*eps*J*np.kron(mark,np.kron(X,np.eye(2))-np.kron(np.eye(2),X))

        def direct(t):
            rho = expm(t*L)[:,4*start].reshape(len(q),2,2)
            pop = np.trace(rho,axis1=1,axis2=2)
            return np.array([pop[q>0].sum(),pop[q==1].sum(),rho[q==1,1,1].sum()/2,
                             rho[q==2,1,1].sum()/2]).real
        def reduced(t):
            pop = expm(t*G)@first
            phase = expm(t*(G+2j*J*eps*mark))@first
            return pop,(pop-phase.real)/4
    def check(t):
        p,o = reduced(t)
        return np.array([p[q>0].sum(),p[q==1].sum(),o[q==1].sum(),o[q==2].sum()])
    return direct,check


def run():
    rng = np.random.Generator(np.random.PCG64(48201))
    rows,counts = [],[]
    for kind in ['C','M']:
        for e in OFFSETS:
            direct,check = devices(kind,e)
            def stage(x):
                t = brentq(lambda z: check(z)[0]-x,0,.6)
                assert min(np.diff([check(z)[0] for z in np.linspace(0,t,41)]))>0
                data = direct(t)
                return data,max(abs(data-check(t))),t
            (a,_,early,_),err0,_ = stage(.001)
            leading = e**2*(a*a/4 if kind=='C' else a**3/3)
            (x,p1,y,b),err,t = stage(.18)
            noisy = .998*y+.001*p1
            rows.append(dict(kind=kind,eps=e,t=t,x=x,one=p1,y=y,b=b,gain=y/b,cost=1/y,
                             noisy=noisy,limiting_stat=noisy/e**2/x**2,
                             leading_rel=abs(early/leading-1),error=max(err0,err,abs(x-.18),abs(a-.001))))
            # Multinomial categories are marked, other with q>0, and q=0.
            # Numerator is part of the denominator sample.
            counts.append(rng.multinomial(100000,[noisy,x-noisy,1-x],size=1000))
    table('early.csv',rows)
    # Each case contributes 1000 consecutive batches in early.csv order.
    # The remaining count in each batch is 100000 minus the two stored columns.
    b = np.concatenate(counts,axis=0)
    np.savetxt(HERE/'batches.csv',b[:,:2],fmt='%d',delimiter=',',
               header='marked,other_across',comments='')


def score():
    with (HERE/'early.csv').open() as f:
        rows = [{k:v if k=='kind' else float(v) for k,v in rr.items()} for rr in csv.DictReader(f)]
    data = np.loadtxt(HERE/'batches.csv',delimiter=',',skiprows=1,dtype=int).reshape(6,1000,2)
    assert data.min()>=0 and data.sum(2).max()<=100000
    assert [(r['kind'],r['eps']) for r in rows]==[(k,e) for k in ['C','M'] for e in OFFSETS]
    summary = []
    for r,b in zip(rows,data):
        assert all(math.isfinite(v) for k,v in r.items() if k!='kind')
        x = b[:,:2].sum(1)/100000
        assert x.min()>0
        z = b[:,0]/100000/r['eps']**2/x**2
        successes = int(((z>=.17)==(r['kind']=='C')).sum())
        gates = [r['error']<1e-11,r['leading_rel']<=.01,r['y']>=.001,r['gain']>100,successes>=950]
        summary.append(dict(kind=r['kind'],eps=r['eps'],cases=len(z),correct=successes,
                       q05_q50_q95=np.quantile(z,[.05,.5,.95]).tolist(),gates=gates,
                       verdict='pass' if all(gates) else 'fail'))
    print(summary)
    (HERE/'early_score.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+chr(10))


if __name__=='__main__':
    if sys.argv[1:]==['run']:
        run()
    elif sys.argv[1:]==['score']:
        score()
    else:
        raise SystemExit('Run python early.py run or python early.py score')
