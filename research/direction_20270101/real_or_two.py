"""Does the same heavy tie have to touch the halves without force AND the electron kind? One relation of the Higgs kind seen as four real numbers, or as two separate ones.   python real_or_two.py"""
import numpy as np,itertools as it,functools as ft
X,Y,Z,I=np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]]),np.diag([1.+0j,-1]),np.eye(2,dtype=complex);kr=lambda *q:ft.reduce(np.kron,q);G=[]
for k in range(5):G+=[kr(*([Z]*k+[s]+[I]*(4-k))) for s in(X,Y)]
mm=lambda l:ft.reduce(np.matmul,l);W=np.real(np.diag((-1j)**5*mm(G)));half=np.where(W>0)[0];B=mm([g for g in G if np.allclose(g.imag,0)]);cut=lambda M:(B@M)[np.ix_(half,half)]
h=np.array([np.real(np.diag(-.5j*G[2*k]@G[2*k+1])) for k in range(5)]).T[half];name=[]
for w in h:
    c,t,s=w[:3],w[3]+w[4],w[3]-w[4];q=abs(sum(c))<1;L=abs(t)>.5;name.append(('Q' if q else 'L') if L else (('u' if s<0 else 'd') if q else ('n' if s<0 else 'e')))
# the four neutral-or-charged members: steps 7..10. a real tie = real mixture of them, a complex one also with the common i
J=G[0]@G[1]+G[2]@G[3]+G[4]@G[5];one=[G[i] for i in(6,7,8,9)];three1=[mm([G[j] for j in(6,7,8,9) if j!=i]) for i in(6,7,8,9)];three2=[G[i]@J for i in(6,7,8,9)]
def kinds(M):
    A=cut(M);o={}
    for i,j in zip(*np.where(abs(A)>1e-9)):
        x=''.join(sorted((name[i],name[j]),key=lambda c:'QLudne'.index(c)));o[x]=max(o.get(x,0),abs(A[i,j]))
    return {k:round(float(v),2) for k,v in sorted(o.items())}
for nm,S in(('one step',one),('three steps, first',three1),('three steps, second',three2)):
    rng=np.random.default_rng(0);r=sum(c*m for c,m in zip(rng.normal(size=4),S));best=None
    print('%-20s real mixture touches'%nm,kinds(r))
    # with the common i: look for mixtures that touch only the upper right halves (u, n)
    T=[cut(m) for m in S];low=np.array([[A[i,j] for i in range(16) for j in range(16) if 'e' in(name[i],name[j]) or 'd' in(name[i],name[j])] for A in T]).T;u,s,v=np.linalg.svd(low);nul=v.conj()[(s<1e-9).nonzero()[0]] if (s<1e-9).any() else []
    print('%-20s with the common i: mixtures that touch u and n only: %d (= one weak pair) ; example touches'%('',len(nul)),kinds(sum(c*m for c,m in zip(nul[0],S))) if len(nul) else None,'; real ones among them:',len(nul)>0 and np.linalg.matrix_rank(np.vstack([np.array(nul).T.imag]),tol=1e-9)==0)
