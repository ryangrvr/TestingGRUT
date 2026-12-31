"""If nobody says which family is which: may the tie that says 'different' touch the halves without force AND the electron kind?   python names.py
Families may be mixed at will (each change acts alike on all of them). A heavy relation that joins two different families carries the name of the pair. Count what is allowed, for N families."""
import numpy as np,itertools as it
rng=np.random.default_rng(5)
def mix(N):Q,R=np.linalg.qr(rng.normal(size=(N,N))+1j*rng.normal(size=(N,N)));Q=Q*(np.diag(R)/abs(np.diag(R)));return Q/np.linalg.det(Q)**(1/N)
def allowed(N):
    P=list(it.combinations(range(N),2));E=np.zeros((N,N,len(P)));[E.__setitem__((i,j,k),1/2**.5) or E.__setitem__((j,i,k),-1/2**.5) for k,(i,j) in enumerate(P)]
    pair=lambda U:np.einsum('ijk,ia,jb,abl->kl',E,U,U,E)                          # how the name of a pair changes when families are mixed
    def count(star,anti=True):                                                     # tables T[i,j,k] that stay as they are: families i and j change with U, the relation with the opposite of the pair, or (star) with the pair itself
        A=[]
        for _ in range(4):
            U=mix(N);D=pair(U);D=D if star else D.conj();A.append(np.kron(np.kron(U.T,U.T),D.T)-np.eye(N*N*len(P)))
        s=np.linalg.svd(np.vstack(A),compute_uv=False);return int((s<1e-9).sum())
    return len(P),count(False),count(True)
print('families | names of pairs | ties to u and n allowed | the same relation, seen from the other side, tied to d and e allowed | name of a pair')
for N in(2,3,4,5):
    p,a,b=allowed(N);print('   %d     |      %2d        |           %d             |                               %d                                     | %s'%(N,p,a,b,{2:'none: it is the same for every mixing',3:'that of the third (its opposite)',4:'six new ones, each its own opposite',5:'ten new ones'}[N]))
# how the light ties, which do prefer families, let the forbidden tie in again: it needs one light tie, and only by loops that go through a tie of n to the light relation (3e-13) or through three light ties of quarks at two loops
V=np.array([[.9743,.2250,.0037],[.2249,.9735,.0418],[.0086,.0411,.9991]]);Yu=np.diag([3e-6,1.5e-3,.45]);Yd=V@np.diag([7e-6,1.4e-4,6.5e-3])@V.T;eps=np.zeros((3,3,3))
for i,j,k in((0,1,2),(1,2,0),(2,0,1)):eps[i,j,k]=1;eps[i,k,j]=-1
t=max(abs(np.trace(eps[k].T@(Yd@Yd.T@Yu))) for k in range(3));y=.02;print('what the light ties let in again: about %.0e by three quark ties at two loops, %.0e by the tie of n. Allowed: 1e-07'%(6*y*t/(16*np.pi**2)**2*1e-2,2*y*3e-13*1e-2/16/np.pi**2))
