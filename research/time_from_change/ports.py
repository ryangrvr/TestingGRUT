"""A time-independent comparison which routes a probe. See PORT_SPEC.md.

Independent implementations use all physical ports and the conjugate clock
energy sectors, respectively. The path bit is a pair of output rails.
"""
import numpy as np
from scipy.sparse import coo_matrix, csr_matrix, diags, eye, kron
from scipy.sparse.linalg import expm_multiply

from clock import E, X, ZERO, J
from relay import TOLS, chain, mean, matrix_elements, spectrum


def incoming(d,n,start):
    active = ZERO*np.cos(d/2)-1j*(X@ZERO)*np.sin(d/2)
    # [position; tag location; active; reference; output rail].
    return np.kron(np.eye(n)[start],np.kron(np.eye(4)[0],
                   np.kron(active,np.kron(ZERO,ZERO))))


def build(L,width,seed,eps,joint,intervention='none'):
    """Build all four tag locations even where the dynamics cannot take them."""
    h,q,start = chain(L,width,seed)
    n = len(q)
    loc = np.eye(4)
    mem = np.diag([0,1,0,0])
    sig = np.kron(X,np.eye(4))
    ref = np.kron(E,np.kron(X,E))
    local = J*(np.kron(loc,sig+ref)+eps*np.kron(mem,sig+int(joint)*ref))
    H = kron(eye(n),csr_matrix(local))+kron(diags(h.diagonal()),eye(32))
    swap = np.eye(4)[[0,2,1,3]]
    R = (np.kron(np.eye(4)+swap,E)+np.kron(np.eye(4)-swap,X))/2
    for stage in [0,1]:
        port = 2*stage  # leading, then trailing
        order = list(range(4))
        order[port],order[1] = order[1],order[port]
        transfer = np.kron(loc[order],np.eye(8))
        # An active outgoing block encounters the same comparator. Blank is inert.
        compare = np.eye(32)
        sl = slice(8*port,8*port+8)
        compare[sl,sl] = R
        step = compare@transfer
        if intervention=='reset':
            step = np.kron(loc[[0,3,2,1]],np.eye(8))@step
        elif intervention=='flip':
            step[8:16] = sig@step[8:16]
        assert np.max(abs(step.T@step-np.eye(32))) < 1e-12
        edge = h*(q[:,None]==stage+1)*(q[None,:]==stage)
        move = kron(coo_matrix(edge),csr_matrix(step))
        H = H+move+move.T
    free = h*(q[:,None]==q[None,:])
    np.fill_diagonal(free,0)
    H = (H+kron(csr_matrix(free),eye(32))).tocsr()
    assert abs(H-H.T).max() == 0
    return H,q,start


def direct_prob(state,q):
    weights = (abs(state.reshape(len(q),4,2,2,2,-1))**2).sum(axis=(1,2,3))
    return (weights[q>=1].sum(axis=(0,1)), weights[q==2].sum(axis=(0,1)),
            weights[q==2,1].sum(axis=0))


def sectors(h,q,start,eps,joint):
    """Only the occupied memory changes rate. ± label X eigenvalues."""
    mask = q==2
    def energ(f):
        return spectrum(h+np.diag((q==1)*(J*eps*f)),start)
    a = energ(1+int(joint))
    b = energ(-1-int(joint))
    r,s = (energ(0),energ(0)) if joint else (a,b)
    terms = [matrix_elements(x,y,mask) for x,y in [(a,a),(b,b),(r,r),(s,s),(r,s)]]
    def read(d,T,tol=TOLS[0]):
        aa,bb,rr,ss,rs = [mean(f,T,tol) for f in terms]
        p = float((aa+bb+rr+ss).real/4)
        odd = ((rr+ss).real-2*(np.exp(1j*d)*rs).real)/8
        return p,odd
    return read


def instantaneous(h,q,start,eps,joint,t,d):
    def get(s,r):
        w,v = spectrum(h+np.diag(J*eps*(s+int(joint)*r)*(q==1)),start)
        return (v@np.exp(-1j*t*w))[q==2]
    a,b,u,v = [get(s,r) for s,r in [(1,1),(-1,-1),(1,-1),(-1,1)]]
    p = sum(np.vdot(z,z).real for z in (a,b,u,v))/4
    dif = u[:,None]-v[:,None]*np.exp(1j*d)
    return p,(abs(dif)**2).sum(axis=0)/8


def delivery(L,width,seed,eps,joint):
    h,q,start = chain(L,width,seed)
    read = sectors(h,q,start,eps,joint)
    w0 = spectrum(h,start)
    base = matrix_elements(w0,w0,q==2)
    rows = []
    for window in (16,None):
        T = L*window if window else None
        def row(tol):
            p,yes0 = read(0,T,tol)
            p2,yes1 = read(np.pi,T,tol)
            assert p>0 and abs(p-p2)<1e-12
            return np.array([p,yes0,yes1,.5+.5*(yes1-yes0)/p,.5+.5*(yes1-yes0),
                             mean(base,T,tol).real/2])
        a = row(TOLS[0])
        tol_err = max(np.max(abs(row(t)-a)) for t in TOLS[1:]) if not T else 0.
        rows.append(dict(L=L,width=width,seed=seed,eps=eps,joint=int(joint),window_L=window or 'infinity',
                         P2=a[0],side_0=a[1],side_pi=a[2],conditional=a[3],all_success=a[4],
                         matched_pi=a[5],tol_spread=tol_err))
    return rows


def onset(width,seed,eps):
    H,q,start = build(4,width,seed,eps,False)
    v0 = incoming(0,len(q),start)
    v = v0.copy()
    target = np.array([1.,1./144,eps**2/400])
    amp = np.empty(3)
    lower = 0.
    # v is the coefficient of t^j. The norms in the leading order suffice.
    for j in range(6):
        values = direct_prob(v,q)
        for i,first in enumerate([1,4,5]):
            if j<first:
                lower = max(lower,float(np.sqrt(values[i][0])))
            if j==first:
                amp[i] = values[i][0]
        v = (-1j/(j+1))*(H@v)
    out = dict(width=width,seed=seed,eps=eps,leading=amp.tolist(),
               lower_amplitude=lower,relative=float(np.max(abs(amp/target-1))))
    # Use the Taylor series to avoid cancellation from diagonalizing near t=0.
    def step(t):
        v = psi = v0
        for j in range(1,25):
            v = (-1j*t/j)*(H@v)
            psi = psi+v
        return [float(p[0]) for p in direct_prob(psi,q)]
    x,p,b = step(.01)
    out.update(at_01=[x,p,b],at_005=step(.005),ratio=b/x**5,doubling=b/step(.005)[2])
    return out


def verify(L,width,seed,eps,joint,control='none'):
    h,q,start = chain(L,width,seed)
    H,_,_ = build(L,width,seed,eps,joint,control)
    d = np.linspace(0,2*np.pi,17) if not eps else np.arange(4)*np.pi/2
    V = np.stack([incoming(a,len(q),start) for a in d],axis=1)
    out = []
    for mult in [.7,1.3,4.]:
        t = mult*L
        state = expm_multiply(-1j*t*H,V)
        _,obs,side = direct_prob(state,q)
        p,y = instantaneous(h,q,start,eps,joint,t,d)
        matched,_ = instantaneous(h,q,start,0.,False,t,d)
        if control=='reset':
            y = np.zeros(len(d))
        if control=='flip':
            y = (1+np.cos(d))*p/4
        out.append(dict(L=L,width=width,seed=seed,eps=eps,joint=int(joint),control=control,
                        time_L=mult,nphases=len(d),P2=p,
                        norm_error=np.max(abs((abs(state)**2).sum(axis=0)-1)),
                        P_error=np.max(abs(obs-p)),side_error=np.max(abs(side-y)),
                        B_0=side[0],B_pi=side[len(d)//2],half_matched_P=matched/2,
                        cond_error=np.max(abs(side/obs-y/p)) if p>1e-8 else -1.))
    return out


def standing():
    # Gauge-dress a real standing wave with the same transfer and output gates.
    h,q,start = chain(6,.5,37006)
    H,_,_ = build(6,.5,37006,0.,False)
    w,u = np.linalg.eigh(h)
    base = u[:,0]
    # In the mixed energy sector, 0,1 and 1,0 denote X eigenbasis labels.
    # The antisymmetric Bell vector is also antisymmetric in the writing basis.
    odd = np.array([0,1,-1,0])/np.sqrt(2)
    sites = [np.kron(np.eye(4)[j],np.kron(odd,E[:,int(j==2)])) for j in range(3)]
    state = np.concatenate([c*sites[j] for c,j in zip(base,q)])
    _,p,b = direct_prob(state,q)
    coo = H.tocoo()
    flows = 2*(state[coo.row].conj()*coo.data*state[coo.col]).imag
    return dict(residual=float(np.linalg.norm(H@state-w[0]*state)),
                output=float(p[0]),side=float(b[0]),
                current=float(np.max(abs(flows))))
