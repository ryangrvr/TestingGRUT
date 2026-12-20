"""An independently prepared stationary state. No adjustable site potentials."""
from common import *
from scipy.optimize import brentq
from network import Tangent,csr

def filling(g,B=0.):
    # q=54 f. Pair-averaged density multiplies record gradients.
    target=(30.-g.e/g.n)/54
    f=np.full(g.n,target);r=np.zeros(g.n)
    A=(D(g.deg)-g.L).tocsr()
    load=g.U.T@(.5*(B*g.flux)**2)
    G=g.G;U=abs(G)
    for j in range(100):
        if B:
            nu=2*f;edge=U@f
            press=load*np.exp(r);diff=G@r
            force=nu*np.sinh(r)+G.T@(edge*np.sinh(diff))+press
            R=D(nu*np.cosh(r)+press)+G.T@D(edge*np.cosh(diff))@G
            if np.max(abs(force))>1.e-12:r-=solve(R.tocsr(),force)
        c=2*(np.cosh(r)-1)+U.T@(np.cosh(G@r)-1)
        z=g.deg+c;h=A@np.sqrt(f*(1-f))
        def response(mu):
            return .5*(1-(z-mu)/np.sqrt((z-mu)**2+4*h*h))
        mu=brentq(lambda m:response(m).mean()-target,-20,20,xtol=5e-14)
        f=response(mu);s=np.sqrt(f*(1-f))
        err=np.max(abs(z-(1-2*f)*(A@s)/s-mu))
        nu=2*f;edge=U@f;diff=G@r;press=load*np.exp(r)
        fr=np.max(abs(nu*np.sinh(r)+G.T@(edge*np.sinh(diff))+press))
        if max(fr,err)<1.e-10:break
    assert min(f)>0 and max(f)<1 and max(fr,err)<1.e-10 and abs(target-f.mean())<1.e-12
    # Ordered reference at the chemical potential of the finite preparation.
    def u(a):return 1/math.sqrt(1+B*B/(2*a))
    def condition(a):return 12*a+u(a)+1/u(a)-2-mu
    fs=brentq(condition,.2,.8)
    z=depth(g.i,g.j,g.n);core=z>=21
    summary=dict(n=g.n,links=g.e,B=B,mu=mu,steps=j+1,chemical_error=err,record_error=fr,
        relative_stock_error=abs(54*f.sum()+g.e-30*g.n)/(30*g.n),
        q_min=54*f.min(),q_max=54*f.max(),q_mean=54*f.mean(),q_core=54*f[core].mean(),
        q_core_max_deviation=54*max(abs(f[core]-fs)),q_ordered=54*fs,
        r_ordered=math.log(u(fs)),r_core_max_deviation=max(abs(r[core]-math.log(u(fs)))),
        d21=int(core.sum()),d12=int((z>=12).sum()),origin_depth=z[0])
    if not B:
        # This excludes all stored energy. The missing amount must stay somewhere.
        e=g.e-h0(54*f[g.i],54*f[g.j]).sum()
        summary.update(excess=e,excess_per_site=e/g.n,if_only_skin=e/(z<12).sum())
    return f,r,fs,summary

def density(g,f):
    s=np.sqrt(f*(1-f));x=(1-2*f)/s
    A=(D(g.deg)-g.L).tocsr()
    Q=D((A@s)/(8*s**3))-D(x)@A@D(x)/8
    tau=2*s[g.i]*s[g.j]/729
    T=g.G.T@D(tau)@g.G
    return Q.tocsr(),T.tocsr(),tau

class BiasedFlux(Tangent):
    """Applied field only. At zero added chemical bias, nu need not be uniform."""
    def __init__(self,g,f,r,B):
        nu=2*f;h=np.exp(-r);d=g.G@r;b=B*g.flux;w=np.exp(r[g.base])
        sr=np.zeros((g.n,3));sr[g.base,g.normal]=b
        S=csr(np.arange(g.e),g.i,sr[g.i,g.axis],(g.e,g.n))
        G=g.G;U=abs(G);edge=U@f
        self.DB=D(h[g.i])
        self.X=-self.DB@S
        self.Y=D(h*(nu+np.sum(sr**2,axis=1)))+G.T@D(edge*h[g.i]*h[g.j])@G
        self.V=g.C.T@D(w)@g.C
        self.F=g.C.T@D(w*b)@g.U
        press=g.U.T@(.5*w*b*b)
        self.H=D(nu*np.cosh(r)+press)+G.T@D(edge*np.cosh(d))@G
        self.J=D(np.sinh(r))+G.T@D(.5*np.sinh(d))@U
        self.Q,self.T,_=density(g,f)
        self.Z=D(1/(nu*h*h))
        self.Qr=D(1/nu)
        self.source=g.C.T@(w*b)
        # Complete the magnetic square. A scaled diagonal dominance certificate
        # on the absolute off-diagonal comparison matrix for the remaining block.
        R=self.H-D(2*press)
        def compare(V):
            Z=abs(V).tocsr()
            return 2*D(V.diagonal())-Z
        L=sp.bmat([[compare(R),-abs(self.J)],[-abs(self.J.T),compare(self.Q)]],format='csr')
        a=solve(L,np.ones(2*g.n))
        self.certificate=dict(min_scale=a.min(),min_product=(L@a).min(),
            rms_drive=np.linalg.norm(self.source)/np.sqrt(g.e),div=max(abs(G.T@self.source)))
        assert min(a)>0 and min(L@a)>0
