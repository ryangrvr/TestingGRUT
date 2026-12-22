# Exact quantum check on 8 sites: the uniform shear with its 14 tensor oscillators, against the clamped estimate.
import numpy as np,sys
from scipy.sparse import diags,identity,kron,csr_matrix
from scipy.sparse.linalg import eigsh
I=1.7;G=[(1,0,0),(0,1,0),(1,1,0),(1,0,1),(0,1,1),(1,1,1)];r=2**-.5
def freq2(g,t):return 4*(g[0]*np.exp(-r*t)+g[1]*np.exp(r*t)+g[2])
def grid(m,h,M):
    t=(np.arange(m)-(m-1)/2)*h;d=np.subtract.outer(np.arange(m),np.arange(m));K=np.where(d==0,np.pi**2/3,2.*(-1.)**np.abs(d)/np.where(d==0,1,d)**2)/h**2/(2*M);return t,K
def exact(levels,m=29,h=.14,sites=8):
    t,K=grid(m,h,sites*I);n=np.arange(levels);X=csr_matrix(np.diag(2.*n+1)+np.diag(n[1:]*1.,1)+np.diag(n[1:]*1.,-1));N=csr_matrix(np.diag(2.*n+1));one=identity(levels,format='csr')
    H=kron(csr_matrix(K),identity(levels**6),format='csr')
    def put(a,j):
        o=identity(1)
        for k in range(6):o=kron(o,a if k==j else one,format='csr')
        return o
    for j,g in enumerate(G):
        w0=np.sqrt(freq2(g,0.));H=H+kron(identity(m),put(w0*N,j),format='csr')+kron(diags((freq2(g,t)-w0**2)/(2*w0)),put(X,j),format='csr')
    e=eigsh(H,k=2,which='SA',tol=1e-9,return_eigenvectors=False);e.sort();return e
def clamped(m=161,h=.05,sites=8):
    t,K=grid(m,h,sites*I);U=sum(np.sqrt(freq2(g,t)) for g in G);return np.linalg.eigvalsh(K+np.diag(U))[:2]
if __name__=='__main__':
    c=clamped();print('clamped',c,c[1]-c[0])
    U=lambda t:sum(np.sqrt(freq2(g,t)) for g in G)/8
    e=1e-3;print('curvature estimate',np.sqrt((U(e)-2*U(0.)+U(-e))/e**2/I))
    for l in map(int,sys.argv[1:]):
        x=exact(l);print(l,x,x[1]-x[0],flush=True)
