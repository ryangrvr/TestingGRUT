"""What the oldest light looks like in a finite flat world: how the tones of the sky go together.
General for all ten kinds: C_ab = (4 pi)^2/V Sum_k P(k) D_l(k) D_l'(k) Re[ i^(l-l') Sum_g exp(-i k.tau_g) Y_a(k) Y_b(M_g^T k) ]
with k on the reciprocal lattice, g the moves besides the lattice, tau_g = M_g O + t_g - O, and O our own place."""
import numpy as np
import os
HERE=os.path.dirname(os.path.abspath(__file__));_T=None
def transfer():
    global _T
    if _T is None:
        f=os.environ.get('SKY_CACHE','/tmp')+'/transfer.npz'
        if not os.path.exists(f):
            import camb
            p=camb.set_params(H0=67.66,ombh2=0.02242,omch2=0.11933,mnu=0.06,tau=0.0561,As=2.105e-9,ns=0.9665,lmax=200);p.set_accuracy(AccuracyBoost=2,lSampleBoost=50,lAccuracyBoost=2);p.NonLinear=camb.model.NonLinear_none
            T=camb.get_transfer_functions(p).get_cmb_transfer_data('scalar');b=camb.get_background(p)
            np.savez(f,L=T.L[:45],q=T.q,D=T.delta_p_l_k[0,:45]*2.7255e6,P=p.scalar_power(T.q),chi=b.tau0-b.tau_maxvis)
        _T=dict(np.load(f))
    return _T
def index(lmax):return np.array([(l,m) for l in range(2,lmax+1) for m in range(-l,l+1)])
def harmonics(lmax,n):                                    # real, orthonormal; columns ordered as index()
    z=n[:,2];s=np.sqrt(np.maximum(0,1-z*z));ph=np.arctan2(n[:,1],n[:,0]);out=np.empty((len(n),(lmax+1)**2-4));P={}
    pmm=np.full(len(n),(1/(4*np.pi))**.5)
    for m in range(lmax+1):
        if m:pmm=pmm*s*((2*m+1)/(2*m))**.5
        P[m,m]=pmm
        if m<lmax:P[m+1,m]=(2*m+3)**.5*z*pmm
        for l in range(m+2,lmax+1):
            A=((4*l*l-1)/(l*l-m*m))**.5;B=(((l-1)**2-m*m)/(4*(l-1)**2-1))**.5;P[l,m]=A*(z*P[l-1,m]-B*P[l-2,m])
    for m in range(lmax+1):
        c,q=np.cos(m*ph)*2**.5,np.sin(m*ph)*2**.5
        for l in range(max(2,m),lmax+1):
            i=l*l-4+l
            if m==0:out[:,i]=P[l,0]
            else:out[:,i+m]=P[l,m]*c;out[:,i-m]=P[l,m]*q
    return out
def endless(lmax):
    T=transfer();return np.array([4*np.pi*np.trapezoid(T['P']*T['D'][l-2]**2/T['q'],T['q']) for l in range(2,lmax+1)])
def closed(cell,moves,place,lmax,kchi=None):
    """cell: rows are lattice vectors in units of the distance to the last scattering surface; moves act on fractions (rows convention of shapes.py)"""
    T=transfer();chi=float(T['chi']);kmax=kchi or 3.2*lmax+18
    V=abs(np.linalg.det(cell));R=2*np.pi*np.linalg.inv(cell).T
    N=[int(kmax*np.linalg.norm(cell[i])/(2*np.pi))+1 for i in range(3)]
    g=np.stack(np.meshgrid(*[np.arange(-a,a+1) for a in N],indexing='ij'),-1).reshape(-1,3)
    half=(g[:,0]>0)|((g[:,0]==0)&((g[:,1]>0)|((g[:,1]==0)&(g[:,2]>0))));g=g[half];k=g@R;s=np.linalg.norm(k,axis=1);o=s<kmax;k=k[o];s=s[o]
    q=s/chi;P=np.interp(q,T['q'],T['P'])*2*np.pi**2/s**3                                     # in units where chi = 1
    lm=index(lmax);l=lm[:,0];D=np.array([np.interp(q,T['q'],T['D'][a-2]) for a in range(2,lmax+1)])[l-2].T
    A=harmonics(lmax,k/s[:,None])*D*np.sqrt(P)[:,None];C=np.zeros((len(l),len(l)));inv=np.linalg.inv(cell)
    sg=(l[:,None]-l[None])%4;same=np.where(sg==0,1.,np.where(sg==2,-1.,0));odd=np.where(sg==1,-1.,np.where(sg==3,1.,0))   # Re i^n x = same*Re x + odd*Im x
    for M,t in moves:
        M=np.array(M,float);W=inv@M.T@cell                                                   # turn acting on row vectors
        tau=place@W+np.array(t)@cell-place;ph=k@tau
        if np.allclose(M,np.eye(3)):B=A
        else:B=harmonics(lmax,(k@W.T)/s[:,None])*D*np.sqrt(P)[:,None]
        c=np.cos(ph)[:,None];C+=2*same*((A*c).T@B)
        if not np.allclose(ph,0):C+=2*odd*(-(A*np.sin(ph)[:,None]).T@B)
    C*=(4*np.pi)**2/V
    m=T['q']*chi>kmax;tail=np.array([4*np.pi*np.trapezoid((T['P']*T['D'][a-2]**2/T['q'])[m],T['q'][m]) for a in range(2,lmax+1)])   # finer waves as in an endless world
    return (C+C.T)/2+np.diag(tail[l-2])
def cost(C,lmax):                                         # information in the sky, in favour of the closed world if it is true, and against it if it is not
    c=endless(lmax)[index(lmax)[:,0]-2];X=C/np.sqrt(c[:,None]*c[None]);w=np.linalg.eigvalsh(X);return .5*np.sum(w-1-np.log(w)),.5*np.sum(1/w-1+np.log(w)),w.min()
