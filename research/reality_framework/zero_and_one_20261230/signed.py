"""Which forces can carry a quantity with a sign, if comparing and joining fit together and nothing is preferred?   python signed.py
Numbers with 1, 2, 4, 8 parts (Hurwitz). A transport respects both operations, so it is an automorphism. Loops: connected groups K of them.
F = what every loop gives back. E = the rest. Asked: E is one kind (irreducible), and plus differs from minus: exactly one pair +-J of turns with J^2=-1
that all loops respect. The turns that all loops respect form R (none), C (one pair: a sign) or H (a whole sphere: no definite sign)."""
import json
import numpy as np
from scipy.linalg import null_space,expm
from scipy.optimize import minimize
def double(M):                                           # Cayley-Dickson: (a,b)(c,d) = (ac - d*b, da + bc*)
    n=len(M);C=np.diag([1]+[-1]*(n-1)).astype(float);T=np.zeros((2*n,)*3);m=lambda a,b:np.einsum('i,j,ijk',a,b,M)
    for i in range(2*n):
        for j in range(2*n):
            x,y=np.eye(2*n)[i],np.eye(2*n)[j];a,b,c,d=x[:n],x[n:],y[:n],y[n:];T[i,j]=np.r_[m(a,c)-m(C@d,b),m(d,a)+m(b,C@c)]
    return T
A={1:np.ones((1,1,1))}
for n in(1,2,4):A[2*n]=double(A[n])
rng=np.random.default_rng(0)
for n in A:x,y=rng.normal(size=(2,n));z=np.einsum('i,j,ijk',x,y,A[n]);assert abs(np.linalg.norm(z)-np.linalg.norm(x)*np.linalg.norm(y))<1e-12
def derivations(M,fixed=()):                             # small transports: D(xy) = D(x)y + xD(y), and D = 0 on the fixed ones
    n=len(M);R=[]
    for i in range(n):
        for j in range(n):
            for k in range(n):
                r=np.zeros((n,n))                        # D[a,b]: e_b -> sum_a D[a,b] e_a
                r[k,:]+=M[i,j];r[:,i]-=M[:,j,k];r[:,j]-=M[i,:,k];R.append(r.ravel())
    for f in fixed:
        for a in range(n):r=np.zeros((n,n));r[a,f]=1;R.append(r.ravel())
    return [v.reshape(n,n) for v in null_space(np.array(R)).T]
def commutant(D):n=len(D[0]);return null_space(np.concatenate([np.kron(np.eye(n),d)-np.kron(d.T,np.eye(n)) for d in D])).shape[1]
def equal_cancel(D):n=len(D[0]);return null_space(np.concatenate([np.kron(np.eye(n),d)+np.kron(d,np.eye(n)) for d in D])).shape[1]
out={}
print('parts | given back | size of the group | parts that change | turns respected by all | a sign?')
for n,fixed in((4,(0,)),(4,(0,1)),(8,(0,)),(8,(0,1)),(8,(0,1,2,3))):
    D=derivations(A[n],fixed);E=[i for i in range(n) if i not in fixed];d=[x[np.ix_(E,E)] for x in D];c=commutant(d);out[f'{n},{len(fixed)}']=[len(D),len(E),c]
    print('%5d | %10d | %17d | %17d | %22d | %s'%(n,len(fixed),len(D),len(E),c,{1:'no: a thing is its own opposite',2:'YES',4:'no: any direction would do'}[c]))
# subgroups of the last-but-one case: SO(3) inside SU(3) splits the six changing parts, so they are not one kind
D=derivations(A[8],(0,1));E=range(2,8);d=[x[np.ix_(E,E)] for x in D];J=A[8][1][np.ix_(E,E)].T;assert max(abs(J@x-x@J).max() for x in d)<1e-9 and np.allclose(J@J,-np.eye(6));print('the sign is multiplication by the one thing that is given back: yes')
# ---- the reviewer's demand: one pair of moves that marks every input ----------------------------------------------
best=lambda N:np.sin(np.pi*(N//2)/N)**2
def score(N,real=False):
    b=0
    for t in range(12):
        G=[]
        for i in range(N):
            for j in range(i):
                m=np.zeros((N,N),complex);m[i,j]=1;m[j,i]=-1;G.append(m)
                if not real:m=np.zeros((N,N),complex);m[i,j]=m[j,i]=1j;G.append(m)
        if not real:
            for i in range(1,N):m=np.zeros((N,N),complex);m[0,0]=1j;m[i,i]=-1j;G.append(m)
        k=len(G);G=np.array(G)
        def f(p):U,V=expm(np.tensordot(p[:k],G,1)),expm(np.tensordot(p[k:],G,1));return -np.linalg.svd(U@V-V@U,compute_uv=False)[-1]**2/4
        r=minimize(f,rng.normal(0,1.5,2*k),method='Powell',options=dict(maxiter=60));b=max(b,-r.fun)
    return b
for N in(2,3,4,5):print('group SU(%d): best mark on every input %.4f (searched %s)'%(N,best(N),'%.4f'%score(N) if N<4 else '-'));out[f'SU({N})']=float(best(N))
print('SO(3): searched %.1e'%score(3,True));json.dump(out,open('signed.json','w'),indent=1)
