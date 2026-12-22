"""Zero-point energy of the tensor waves as a function of one uniform shear, at zero counterterm.

On-site kinetic energy is unchanged when every coframe is multiplied by one constant matrix S. The torsion energy is not:
its differences run along fixed lattice axes. A uniform metric q then gives both tensor waves w^2 = q^ij d_i d_j,
d = 2 sin(k/2) (checked in waves()). Their zero-point energy per site is a potential for the uniform shear."""
import numpy as np
I=1.7;EYE=np.eye(3)
SYM=np.array([np.outer(v,v) for v in EYE]+[(np.outer(EYE[i],EYE[j])+np.outer(EYE[j],EYE[i]))/2**.5 for i,j in((0,1),(0,2),(1,2))])
def waves(q0,d):
    """Physical squared frequencies from the full three-term torsion scalar with explicit inverse metrics."""
    w,U=np.linalg.eigh(q0);V=(U*w**-.5)@U.T;g=np.linalg.inv(q0)
    u=np.einsum('ai,sij->saj',V.T,SYM)/2;T=np.einsum('i,saj->saij',d,u);T=T-T.swapaxes(-1,-2)
    T=np.einsum('ka,saij->skij',V,T);low=np.einsum('kl,slij->skij',q0,T);v=np.einsum('sjji->si',T)
    H=.25*np.einsum('skij,tlmn,kl,im,jn->st',low,low,g,g,g)+.5*np.einsum('skij,tlmn,jl,im,kn->st',low,low,g,g,g)-np.einsum('si,tj,ij->st',v,v,g)
    root=np.sqrt(np.linalg.det(q0));tr=np.einsum('sij,ij->s',SYM,q0)
    kin=(np.einsum('sij,tkl,ik,jl->st',SYM,SYM,q0,q0)-.5*np.outer(tr,tr))/I/root;pot=4*I*root*H
    null=lambda C:np.linalg.svd(C)[2][4:].T
    h=null(np.vstack([np.einsum('sij,j->is',SYM,g@d),np.einsum('sij,ij->s',SYM,g)]));p=null(np.vstack([np.einsum('sij,j->is',SYM,d),tr]))
    X=np.linalg.pinv(h)@kin@p;Y=np.linalg.pinv(p)@pot@h
    return np.sort(np.linalg.eigvals(X@Y).real),max(np.abs(kin@p-h@X).max(),np.abs(pot@h-p@Y).max())
def squares(L):
    """d_i^2, sin k_i and weights. L=0 is the infinite lattice, by Gauss-Legendre quadrature."""
    if L:k=2*np.pi*np.arange(L)/L;w=np.full(L,1/L)
    else:
        x,w=np.polynomial.legendre.leggauss(120);k=np.pi*(x+1)/2;w=w/2      # even in k, half the zone
    return 4*np.sin(k/2)**2,np.sin(k),w
def curvature(L,shear='plus',only=None):
    """Second derivative of the zero-point energy per site for a unit-normalized shear. Two waves of w/2 each."""
    a,s,w=squares(L);x,y,z=np.meshgrid(a,a,a,indexing='ij');W=np.einsum('i,j,k->ijk',w,w,w);f=x+y+z;m=f>0
    if only=='z':m=m&(x==0)&(y==0)
    f=f[m];W=W[m];x,y=x[m],y[m]
    if shear=='plus':first,second=(y-x)/2**.5,(x+y)/2
    else:
        # The mixed difference is averaged to common sites, d_x d_y -> sin k_x sin k_y. This interpolation is a choice.
        p,q,_=np.meshgrid(s,s,s,indexing='ij');first,second=-2**.5*(p*q)[m],(x+y)/2
    return float((W*(second/(2*np.sqrt(f))-first**2/(4*f**1.5))).sum())
def gap(c,species=1):return float(np.sqrt(species*c/I))
def differenced_sum(L):return float((2*np.sin(np.pi/L))**2/(2*I))
