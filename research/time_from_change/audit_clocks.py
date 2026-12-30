"""Exact finite-state and free-proposal checks. No GRUT chains are sampled.
Run python3 audit_clocks.py with NumPy and SciPy. See AUDIT_CLOCKS.md.
"""
from itertools import product
from math import exp, pi
import numpy as np
from scipy.linalg import expm

def close(x, y):
    np.testing.assert_allclose(x, y, rtol=0, atol=2e-12)


def entropy(p):
    x = p[p > 0]
    return -(x * np.log2(x)).sum()


def summary(joint):
    ha, hb = entropy(joint.sum(1)), entropy(joint.sum(0))
    hj = entropy(joint)
    return ha, hb, hj - hb, hj - ha, ha + hb - hj


def best(p, q):
    """Equal priors, only one observed item."""
    return 0.5 + 0.25*np.abs(p-q).sum()


def orbit(s):
    return min(t[k:]+t[:k] for t in (s, s[::-1]) for k in range(len(s)))


def ring():
    # In the specified preparation, a single color is conserved. Remove it.
    states = list(product((0, 1), repeat=6))[1:]
    index = {s:i for i,s in enumerate(states)}
    orbits = sorted(set(map(orbit, states)))
    G = np.eye(len(orbits))[[orbits.index(orbit(s)) for s in states]]
    count = np.eye(7)[[sum(s) for s in states]]
    n = len(states)
    rate = np.zeros((n,n))             # row convention
    toggle = np.zeros((2,n,n))
    assign = np.zeros_like(toggle)
    for i,s in enumerate(states):
        for a, sign in product(range(6), (-1, 1)):
            b = (a + sign) % 6
            def target(value):
                return index[s[:b]+(value,)+s[b+1:]] if s[a] else i
            rate[i,target(1-s[b])] += 1
            rate[i,i] -= 1
            # Two alternative implementations, attempts at twice the rate.
            for coin in (0,1):
                toggle[coin,i,target(s[b]^coin)] += 1/12
                assign[coin,i,target(coin)] += 1/12
    u = np.ones(n)/n
    close(rate, rate.T)
    close(rate.sum(1), 0)
    assert np.linalg.matrix_rank(rate) == n-1
    for gates in (toggle, assign):
        close(gates.sum(2), 1)
        close(24*(gates.mean(0)-np.eye(n)), rate)
    P = expm(rate)
    close(P.sum(1), 1)
    close(P, P.T)
    close(u@P, u)
    # t=1,2,3. The two possible colors add one bit to all marginal entropies
    # and mutual informations, while conditional entropies stay unchanged.
    day1 = P[index[(1,0,0,0,0,0)]]
    print('states, unlabeled shapes', n, len(orbits))
    for name, g in [('named',np.eye(n)), ('shape',G), ('count',count)]:
        prev = summary(g.T @ (day1[:,None]*P) @ g)
        nxt = summary(g.T @ ((day1@P)[:,None]*P) @ g)
        eq = summary(g.T @ (u[:,None]*P) @ g)
        close(prev[1], nxt[0])
        close(nxt[3]-prev[2], nxt[1]-prev[0] + prev[4]-nxt[4])
        close(eq[2], eq[3])
        print(name, 'residual past/future %.9f %.9f gap %.9f' %
              (prev[2], nxt[3], nxt[3]-prev[2]))
        print('  prior H past/future %.9f %.9f' % (prev[0], nxt[1]))
        print('  I past/future %.9f %.9f settled each %.9f' %
              (prev[4], nxt[4], eq[4]))
    # Choose a typical actual jump in stationary flow, then wait a lag.
    # Flow is proportional to the rate of each directed state change.
    pop = np.array([sum(s) for s in states])
    write = rate*(pop[None,:] > pop[:,None])
    clear = rate*(pop[None,:] < pop[:,None])
    close(write,clear.T)
    close(write.sum(),clear.sum())
    after = np.stack([a.sum(0)/a.sum() for a in (write,clear)])
    before = np.stack([a.sum(1)/a.sum() for a in (write,clear)])
    close(before, after[::-1])
    # Observe at a uniformly sampled stationary time, no supplied lag.
    # Random-time sampling weights states by residence, unlike jump sampling.
    out = -np.diag(rate)
    last = np.column_stack((write.sum(0),clear.sum(0)))/out[:,None]
    following = np.column_stack((write.sum(1),clear.sum(1)))/out[:,None]
    close(last.sum(1),1)
    close(last,following[:,::-1])
    def success(g):
        return (g.T@(last/n)).max(1).sum()
    close(success(G),success(np.eye(n)))
    # Independent rational count. k filled sites and e occupied-occupied edges
    # give P(last write | shape) = e/k.
    from fractions import Fraction
    previous = [Fraction(sum(x*y for x,y in zip(s,s[1:]+s[:1])),sum(s))
                for s in states]
    assert sum(previous)/n == Fraction(43,105)
    assert sum(max(z,1-z) for z in previous)/n == Fraction(26,35)
    close([float(z) for z in previous],last[:,0])
    close(success(G),26/35)
    close(success(count),32/45)
    # Waiting times for both directions in rate units.
    close(out,2*pop)
    print('random snapshot  P(last write), prior best, count best, shape best')
    print('%.9f %.9f %.9f %.9f' % ((u@last)[0], max(u@last), success(count), success(G)))
    # A typical proposed attempt includes no-ops. Coin is fresh and external.
    t = u @ toggle
    a = u @ assign
    close(t, np.stack([u,u]))
    close(a.mean(0),u)
    close(best(*(a@G)),11/18)
    close(best(*(after@G)),23/32)
    print('lag  jump(shape) jump(count) reverse(shape) toggle  assign')
    K = np.eye(n)
    for k in range(4):
        y = after@K
        back = before@K  # stationary backward kernel equals P
        close(y, back[::-1])
        close(best(*(y@G)),best(*y))
        print('%d    %.9f %.9f %.9f    %.6f %.9f' %
              (k,best(*(y@G)),best(*(y@count)),best(*(back@G)),
               best(*(t@K@G)),best(*(a@K@G))))
        K = K@P


def free(d, acceptance=1., N=12):
    """Mean and standard deviation of the free displacement statistic.
    Each attempt chooses one point, adds a 4D Gaussian, subtracts mean drift.
    Second moment uses cos(A)cos(B) = (cos(A+B)+cos(A-B))/2.
    """
    z = 2*pi*pi*d*d
    def factor(coeff2):
        return 1-acceptance + acceptance*np.exp(-z*coeff2).mean()
    # Tagged point 0, coordinate 0. Coefficients indexed by point chosen.
    e = np.eye(N)-1/N
    u = e[0]
    one = factor(u*u)
    both = []
    for v,axis,sign in product(e,range(4),(-1,1)):
        both.append(factor((u+sign*v)**2 if axis==0 else u*u+v*v))
    both = np.array(both)
    lag = N*np.arange(16,31)
    mean = (one**lag).mean()
    moment = np.mean([(both**min(i,j)).mean()*one**abs(i-j)
                      for i,j in product(lag,repeat=2)])
    return mean, np.sqrt(max(0.,moment-mean**2))


def proposals():
    print('d, independent acceptance, free mean, free SD')
    for d,a in [(0.5,1.),(0.0235298,1.),(0.0235298,1/12),
                (0.0235298,5/192),(0.0235298,17/384),(0.0235298,13/96)]:
        mean,sd = free(d,a)
        print('%.7f %.8f %.11g %.9f' % (d,a,mean,sd))
    mean,sd = free(.0235298)
    lower = 1-sd**2/(sd**2+(mean-.5)**2)
    print('free probability above 0.5 at small width, lower bound %.7f' % lower)
    close(free(0.),[1.,0.])
    close(free(.5,0.),[1.,0.])


if __name__ == '__main__':
    ring()
    proposals()
