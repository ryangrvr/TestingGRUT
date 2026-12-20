"""All-mode curvature and low-to-high k probes on the first large survivor."""
from pathlib import Path
import sys,json,math
import numpy as np
from scipy.optimize import brentq,minimize_scalar
from scipy.sparse import bmat,eye
from scipy.sparse.linalg import splu
from bound import lower
from network import Graph,solve
from prediction import poles

def certify(t):
    # q for the comparison matrix [R, -|J|; -|J|^T,Q] with a positive image.
    R=lower(t)
    Q=t.Q;A=abs(t.J)
    ones=np.ones(t.g.n)
    r=solve(R,A@ones+1e-6)
    v=np.r_[R@r-A@ones,Q@ones-A.T@r]
    z=np.r_[r,ones]
    assert r.min()>0
    check=dict(min_test_entry=min(z),min_image=min(v),ratio_floor=np.min(v/z))
    if min(v)>1.e-10:return dict(method="positive_vector",**check)
    # A weaker comparison can fail. Test the signed relaxed-flux bound itself,
    # after a small diagonal subtraction. Positive pivots are required.
    root=math.sqrt(t.nu)
    H=bmat([[R/t.nu,t.J/root],[t.J.T/root,Q]],format="csc")
    H=(H+H.T)*.5-1.e-5*eye(H.shape[0],format="csc")
    F=splu(H.tocsc(),permc_spec="MMD_AT_PLUS_A",diag_pivot_thresh=0.,
           options={"SymmetricMode":True,"Equil":False})
    assert np.array_equal(F.perm_r,F.perm_c)
    p=F.U.diagonal()
    a=np.cos(np.arange(len(p))*.713)
    x=F.solve(a)
    err=max(abs(H@x-a))
    assert err<1.e-8 and min(p)>0
    return dict(method="shifted_symmetric_pivots",pivots=len(p),min_pivot=min(p),shift=1.e-5,
                solve_inf=err,comparison=check)

def predict(c,a):
    # Material quantities are calibrated once at the reference filling.
    beta=c["targets"];nu=c["stock"]/a**3
    u=(1+1/a)**(-.5);eps=beta["epsilon"]
    cs2=nu*beta["compress"]/(beta["inferred_m"]+eps*(.5*(u+1/u)-1)+nu*beta["compress"])
    alpha=eps*.5*(u-1/u)/math.sqrt(beta["compress"]*beta["I"]/a**3)
    kJ=math.sqrt(max(0.,alpha**2-u))
    def growth(k):
        v,_=poles(k,1.,u,cs2,alpha)
        return math.sqrt(max(0.,-v[0]))
    peak=0. if not kJ else minimize_scalar(lambda k:-growth(k),bounds=(0,kJ),method="bounded").x
    return dict(kJ=kJ,c2=cs2,alpha=alpha,peak=peak,gamma_max=growth(peak) if peak else 0.,
               gamma=[growth(k) for k in [.25,1.,math.pi]])

def run(w):
    c=json.loads((w/'calibration.json').read_text())['32768'];g=Graph(w,c['seed'])
    beta=c["targets"];f=beta["epsilon"]/(c["stock"]*beta["compress"])
    ac=brentq(lambda a:f*a/(4*math.sqrt(1+1/a))-1,1.,20.)
    rows=[]
    for a in (1.,2.,4.,5.,8.):
        nu=c["stock"]/a**3;B=c["static"]["b"]/a**2
        t=g.tangent(nu,B);check=certify(t)
        K,M=t.matrices(True)
        read=[]
        # Actual initial squared frequency of a projected gauge kick at three chart k.
        # The PSD result bounds the growth of every mode, independent of these probes.
        for k in (.25,1.,math.pi):
            p=np.zeros(K.shape[0]);p[:g.e]=g.impulse(k,1,0)
            y=M@p
            read.append(dict(k=k,mean_squared=(y@(K@y))/(p@y),
                             max_exponential_growth=0.))
        rows.append(dict(a=a,nu=nu,B=B,audit=t.audit,certificate=check,graph=read,
                         continuum=predict(c,a)))
        print(a,check,rows[-1]['continuum'],flush=True)
    (w/"stability.json").write_text(json.dumps(dict(seed=g.seed,calibrated_continuum_crossing=ac,
                                            results=rows),indent=2,allow_nan=False)+"\n")
if __name__=="__main__":run(Path(sys.argv[1]))
