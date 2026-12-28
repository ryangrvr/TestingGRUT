"""If the order of two moves matters, the difference stands at right angles to both. For ONE_TWO_THREE.md, section 4.    python order_matters.py"""
# 1. every finite dimensional "same move, equally far" algebra: is [u,v] at right angles to u and v, and what is the smallest one where order matters?
import numpy as np,itertools as it
rng=np.random.default_rng(1);comm=lambda a,b:a@b-b@a
def su(n):
    B=[]
    for i in range(n):
        for j in range(i):E=np.zeros((n,n),complex);E[i,j]=1;B+=[(E-E.T)/2**.5,1j*(E+E.T)/2**.5]
    for k in range(1,n):d=np.zeros(n);d[:k]=1;d[k]=-k;B.append(1j*np.diag(d)/np.linalg.norm(d))
    return np.array(B)
ip=lambda a,b:-np.trace(a@b).real
for n in(2,3,4):
    B=su(n);w=0
    for _ in range(500):u,v=[np.tensordot(rng.normal(size=len(B)),B,1) for _ in'ab'];c=comm(u,v);w=max(w,abs(ip(c,u)),abs(ip(c,v)))
    print(f'turns of {n} states: {len(B)} directions, largest part of [u,v] along u or v {w:.1e}')
# 2. two directions, order matters: shift and stretch, x -> a x + b. The same move does not carry all equally far
u=np.array([[1.,0],[0,0]]);v=np.array([[0,1.],[0,0]]);print('shift and stretch: [u,v]=v?',np.allclose(comm(u,v),v),'so the difference of the orders lies along v, and no measure of distance can be the same for all')
# all real algebras of two directions up to change of basis: [u,v]=0 or [u,v]=v. An invariant length would need <v,v>=<[u,v],v>=0
# 3. how large is the smallest circle, torus or turn where order matters: dimension of compact algebras = centre + simple ones, 3,8,10,14,...
simple=sorted({n*n-1 for n in range(2,6)}|{n*(2*n+1) for n in range(2,5)}|{n*(2*n-1) for n in range(4,6)}|{14,52,78,133,248});print('directions of the simple ones',simple[:8])
