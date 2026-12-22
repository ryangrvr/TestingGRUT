"""The two-bank separation lock, exactly, at any pump. The recorded calculation is native_banks_and_axes/native_coframe.py.

Conserved charge q = n+ - n- leaves a tridiagonal matrix. No state is left out except far beyond the wall,
where the retained tail is below 1e-20. Without a pump limit the lock is an invariant of SU(1,1) and the pair is a free
particle on the hyperbolic plane: E = -K/k + (1/4 + rho^2)/(2I), a continuum with no gap."""
import numpy as np
from scipy.linalg import eigh_tridiagonal
I=1.7
def raising(n,k,P):return np.sqrt((n+1)*(n+2*k))*np.sqrt((1-2*n/P)*(1-(2*n+1)/P))
def lowest(k,P,q,cut):
    n=np.arange(min(P//2-q+1,cut),dtype=float);K=k*k/I
    a,v=eigh_tridiagonal(K*(n/k+(n+q)/k+n*(n+q)/k**2),-K*raising(n[:-1],k,P)*raising(n[:-1]+q,k,P)/(2*k*k),select='i',select_range=(0,0))
    return a[0],v[:,0]
def pair(k,P):
    cut=int(400+60*(P*I)**(1/3));a,u=lowest(k,P,0,cut);b,v=lowest(k,P,1,cut);tail=max(u[-1]**2,v[-1]**2) if cut<P//2 else 0.
    rho=float(np.sqrt(max(0,2*I*(a+k/I-1/(8*I)))))          # K/k = k/I
    return dict(k=k,pump=P,gap=float(b-a),above_threshold=float(a+k/I-1/(8*I)),rho=rho,limit_law=float(rho**2*np.arctan(2*rho)/(np.pi*I)),tail=float(tail))
def slope(k,P):
    a,b=pair(k,P//2)['gap'],pair(k,P*2)['gap'];return float(np.log(b/a)/np.log(4))
def coherent(k,P):
    """The recorded mean-field uniform frequency and spectral sum of the same lock."""
    z=1-1/P;stiff=2*k*k/I/(P-1);inv=(1+1/z)/(2*I);return float(z*np.sqrt(stiff*inv)),float(z*z*inv/2)
def additive(k,P):
    """Control: the literal square of the difference of the two banks, which is not shear invariant."""
    r=lambda n:raising(n,k,P);norm=1-1/P;E=[]
    for q in(0,1):
        n=np.arange(P//2-q+1,dtype=float);N=P//2
        s=lambda n:np.where(n<N,r(np.minimum(n,N-1))**2,0)+np.where(n>0,r(np.maximum(n-1,0))**2,0)
        E.append(eigh_tridiagonal((s(n)+s(n+q))/(4*I*norm),-r(n[:-1])*r(n[:-1]+q)/(2*I*norm),select='i',select_range=(0,0))[0][0])
    return float(E[1]-E[0])
