"""Cheapest LOCAL field (no net flux through the world) that changes the index. Draw a rough field with index != 0, cool it to the edge where the
index would be lost, then slide along that edge to least action. Periodic action: every turn is taken between -pi and pi."""
from lib import *
import scipy.sparse as ss
from scipy.sparse.linalg import eigsh
kind=sys.argv[1];box=eval(sys.argv[2]);seed=int(sys.argv[3]);rho=float(sys.argv[4]);s0=int(sys.argv[5]);T=float(sys.argv[6]);t0=time.time()
o=world(kind,box,seed);g=np.random.default_rng(s0);nc,m=o.n,o.m;LU=splu((o.M+1e-6*ss.identity(m)).tocsc());DQ=np.linalg.qr(o.D)[0];g5=np.diag(sl.G5).real
def level(th):
    w,u=eigh(o.rule(th)-rho*np.diag(o.g5),driver='evr',check_finite=False) if 4*nc<900 else (None,None)
    if w is None:w,u=eigsh(o.sparse(th,rho).tocsc(),6,sigma=1e-7,which='LM',tol=1e-7)
    k=np.argmin(abs(w));u=u[:,k].reshape(nc,4);e=np.exp(1j*th);a=np.einsum('la,a,lab,lb->l',u[o.i].conj(),g5,o.h1,u[o.j]);return w[k],2*(1j*e*a).real
def act(th):f=arg(o.F@th);return float((f**2).sum()/(8*np.pi*EVEN[kind])),float(abs(f).max()),LU.solve(o.F.T@f)
# slope check
th=o.field(.3,g);l,s=level(th);d=g.normal(size=m)*1e-5;assert abs(level(th+d)[0]-level(th-d)[0]-2*s@d)<1e-3*abs(2*s@d)+1e-9
found=[];tried=0;nz=0
while time.time()-t0<T:
    th=o.field(g.choice([.4645,.8]),g);tried+=1;q=index(o,th,rho)
    if q==0:continue
    nz+=1;hi=th;lo=None
    for _ in range(40):# cool
        c,mx,r=act(hi);x=hi-.15*r
        if index(o,x,rho)==0:lo=x;break
        hi=x
        if time.time()-t0>T:break
    if lo is None:continue
    for _ in range(8):
        x=(lo+hi)/2
        if index(o,x,rho)==0:lo=x
        else:hi=x
    th=(lo+hi)/2;first=act(th)[0];old=9e9;ok=False
    for it_ in range(200):# slide
        if time.time()-t0>T:break
        lam,sl_=level(th);c,mx,r=act(th);par=DQ@(DQ.T@sl_);y=LU.solve(sl_-par)+par;x=th-.12*r
        for _ in range(4):
            lam,s2=level(x);dl=s2@y
            if abs(dl)<1e-12:break
            st=-lam/dl;st=np.clip(st,-1/abs(y).max(),1/abs(y).max());x=x+st*y
            if abs(lam)<1e-6:break
        th=x;c=act(th)[0]
        if it_%10==9:
            if abs(old-c)<2e-3*c:ok=True;break
            old=c
    lam,_=level(th);c,mx,_=act(th)
    if abs(lam)<1e-3:found.append((c,mx,first,ok));np.save(f'edge_{kind}_{round(np.prod(box))}_{seed}_{rho}_{s0}_{len(found)}.npy',th)
found.sort();print(kind,round(float(np.prod(box))),'places net',seed,'depth',rho,'| draws',tried,'with index',nz,'| least c found:',[f'{c:.3f} (largest turn {a:.2f}, start {b:.1f}, settled {k})' for c,a,b,k in found[:5]],flush=True)
