"""Reduction of a closed two-carrier relay. See TEST_SPEC.md and README.md.

Absolute amplitudes never set a stopping time. Finite windows are test windows,
not inputs to the decoder. All coordinates refer to internal path sites.
"""
from itertools import combinations
import numpy as np
from clock import J, X, E, D, ZERO, signal, error

TOLS = (1e-10, 1e-8, 1e-12)


def chain(L, width, seed):
    sites = np.random.Generator(np.random.PCG64(seed)).uniform(-width, width, L)
    xy = list(combinations(range(L), 2))
    index = {p:j for j,p in enumerate(xy)}
    n = len(xy)
    H = np.zeros((n,n))
    for j,(x,y) in enumerate(xy):
        H[j,j] = sites[x]+sites[y]
        for p in ((x+1, y), (x, y+1)):
            if p in index:
                H[j,index[p]] = H[index[p],j] = -1.
    q = (np.array(xy) >= L//2).sum(1)
    start = index[(0,L//3)]
    return H,q,start


def spectrum(H,start):
    w,v = np.linalg.eigh(H)
    return w, v*v[start,:]


def matrix_elements(a,b,mask):
    """Spectral coefficients of <psi_a(t)|P|psi_b(t)>."""
    wa,va = a
    wb,vb = b
    return wa[:,None]-wb, va[mask].T@vb[mask]


def mean(term,T=None,tol=TOLS[0]):
    diff,coeff = term
    if T is None:
        return coeff[np.abs(diff)<tol].sum()
    arg = diff*T/2
    return (coeff*np.exp(1j*arg)*np.sinc(arg/np.pi)).sum()


def availability(L,width,seed):
    H,q,start = chain(L,width,seed)
    spec = spectrum(H,start)
    probs = np.empty((3,3))
    for j in range(3):
        term = matrix_elements(spec,spec,q==j)
        probs[:,j] = [mean(term,tol=tol) for tol in TOLS]
    p = probs[0]
    diag,vec = np.linalg.eigh(H)
    # A standing-wave comparator, using a real ground state dressed at each q.
    stationary = np.bincount(q,weights=vec[:,0]**2)
    current = abs((vec[:,0].conj()*1j)@(H@(q*vec[:,0])) - (vec[:,0].conj()*1j*q)@(H@vec[:,0]))
    return dict(L=L,width=width,seed=seed,P0=p[0],P1=p[1],P2=p[2],all_success=.5+p[2]/4,
                sum_error=abs(p.sum()-1),tol_spread=error(probs-p),
                standing_q2=stationary[2], standing_current=current)


def rate_rows(L,width,seed,delta):
    H,q,start = chain(L,width,seed)
    # With perfect exchange the only active mobile label occupies the memory
    # exactly at q=1. A blank elsewhere contributes the same scalar in each arm.
    def branch(s):
        return spectrum(H + np.diag((q==1)*(s*J*delta)), start)
    a,b = branch(1),branch(-1)
    f = [matrix_elements(u,v,q==2) for u,v in [(a,a),(b,b),(a,b)]]
    def extract(T,tol):
        aa,bb,cross = [mean(g,T,tol) for g in f]
        p = (aa.real+bb.real)/2
        if p<=0:
            raise ValueError("no output support")
        return np.array([p,cross.real/p,cross.imag/p,abs(cross)/p,
                         .5+.25*cross.real/p,.5+.25*cross.real])
    rows = []
    for window in [1,4,16,None]:
        T = L*window if window else None
        r = extract(T,TOLS[0])
        spread = max(error(extract(T,eps)-r) for eps in TOLS[1:]) if T is None else 0.
        rows.append(dict(L=L,width=width,seed=seed,delta=delta,
                         window_L=window or 'infinity',P2=r[0],real=r[1],imag=r[2],
                         modulus=r[3],success=r[4],all_success=r[5],tol_spread=spread))
    return rows


def full_check(delta,kind):
    """Build all forward and reverse links, with no propagation reduction.

    One active block among four locations, two internal levels, a two-level
    reference and 15 positions. Keep the full 240-dimensional sector.
    """
    L = 6
    h,q,start = chain(L,.5,36001)
    loc = np.eye(4)
    n = len(q)
    Xs = np.kron(X,E)
    Xr = np.kron(E,X)
    local = np.kron(loc,J*(Xs+Xr))+np.kron(np.diag([0,1,0,0]),J*delta*Xs)
    # Drop the scalar -3/4 for each block (including all blanks).
    H = np.kron(np.eye(n),local)
    H += np.kron(np.diag(h.diagonal()),np.eye(16))
    for j,k in zip(*np.nonzero(np.triu(h,1))):
        step = np.eye(16)
        if q[j]!=q[k]:
            assert q[k]==q[j]+1
            S = loc[[1,0,2,3]] if q[j]==0 else loc[[0,2,1,3]]
            step = np.kron(S,np.eye(4))
            if kind=='reset':
                step = np.kron(loc[[0,3,2,1]],np.eye(4))@step
            if kind=='flip':
                step[4:8] = Xs@step[4:8]
            if kind=='identity':
                step = np.eye(16)
        H[16*k:16*k+16,16*j:16*j+16] = -step
        H[16*j:16*j+16,16*k:16*k+16] = -step.T

    w,v = np.linalg.eigh(H)
    psi0 = np.column_stack([np.kron(np.eye(n)[start],np.kron(loc[0],np.kron(signal(s),ZERO)))
                           for s in [1,-1]])
    c = v.T@psi0
    errs = {'energy_distributions':error(abs(c[:,0])**2-abs(c[:,1])**2),
            'hermitian':error(H-H.T)}
    def update(label,x):
        errs[label] = max(errs.get(label,0.),error(x))
    spectrum0 = spectrum(h,start)
    a = spectrum(h+np.diag(J*delta*(q==1)),start)
    b = spectrum(h-np.diag(J*delta*(q==1)),start)
    def wave(pair,t):
        return pair[1]@np.exp(-1j*pair[0]*t)
    for t in [0.,.31,1.37,3.5,5.82,19.17]:
        ph = np.exp(-1j*w*t)[:,None]
        y = v@(ph*c)
        update('norm',y.conj().T@y-E)
        update('energy',y.conj().T@H@y-psi0.conj().T@H@psi0)
        update('reversal',v@(ph.conj()*(v.T@y))-psi0)
        yy = y.reshape(n,4,4,2)
        left,right = wave(a,t),wave(b,t)
        for stage in [0,1,2]:
            sel = q==stage
            u = yy[sel]
            observed = (abs(u)**2).sum(axis=(0,1,2))
            p = ((abs(left[sel])**2+abs(right[sel])**2)/2).sum()
            cross = np.vdot(left[sel],right[sel]).real
            if kind!='exchange':
                assert not delta
                p = cross = sum(abs(wave(spectrum0,t)[sel])**2)
            update('position',observed-p)
            expected = {'exchange':[0,1,2], 'identity':[0,0,0],
                        'reset':[0,3,1], 'flip':[0,1,2]}[kind][stage]
            for port in range(4):
                z = u[:,port]
                update('port', (abs(z)**2).sum(axis=(0,1)) - (p if port==expected else 0))
                measured = np.einsum('jit,ik,jkt->t',z.conj(),D,z)
                contrast = cross*.5 if port==expected else 0.
                if kind=='flip' and stage:
                    contrast *= -1
                update('D',measured-np.array([1.,-1.])*contrast)
    return errs
