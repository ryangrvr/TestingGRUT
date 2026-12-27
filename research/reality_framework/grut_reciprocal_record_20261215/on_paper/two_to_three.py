"""An independent check of a reviewer's claims about the smallest step two to three. Every contact carries the smallest turn.    python two_to_three.py      a second; writes two_to_three.json"""
import os,json
import numpy as np
from itertools import permutations
from fractions import Fraction
HERE=os.path.dirname(os.path.abspath(__file__));e=np.array([[0,1],[-1,0]])/2**.5
s=[np.array([[0,1],[1,0]])/2,np.array([[0,-1j],[1j,0]])/2,np.array([[1,0],[0,-1]])/2]
def balanced(n):J=[sum(np.kron(np.kron(np.eye(2**i),p),np.eye(2**(n-1-i))) for i in range(n)) for p in s];w,v=np.linalg.eigh(sum(j@j for j in J));return v[:,w<1e-9]
c0=balanced(4);c0=np.linalg.svd(np.hstack([c0.real,c0.imag]))[0][:,:2];C=c0.reshape(2,2,2,2,2);inv=np.linalg.pinv# the two ways, as real numbers
# the two old cells: top (outer walls a0 a1 a2) and bottom (b0 b1 b2), one contact between. The three new cells k: outer walls a_k, b_k, and a contact to the next and to the last around the new link
A=np.einsum('abcxp,defyq,xy->abcdefpq',C,C,e).reshape(64,4)
B=np.einsum('adxyp,beztq,cfuvr,yz,tu,vx->abcdefpqr',C,C,C,e,e,e,optimize=True).reshape(64,8)
R={};rk=lambda M:int(np.linalg.matrix_rank(M,1e-9));K=np.linalg.svd(B)[2][rk(B):].conj().T# new states that look like nothing from outside
R['seen from outside']=dict(old=rk(A),new=rk(B),old_within_new=rk(np.hstack([A,B]))==rk(B),new_states_that_cannot_be_seen=K.shape[1])
g=np.linalg.eigvalsh(A.conj().T@B@B.conj().T@A);h=np.linalg.eigvalsh(A.conj().T@inv(B@B.conj().T)@A);R['strength of old to new, eigenvalues']=[float(x) for x in g];R['in ratio to the largest = 18']=[round(float(x),9) for x in g*18/g.max()]
R['cost of keeping what the outside sees, eigenvalues']=[float(x) for x in h];R['one over them, largest = 18']=[round(float(x),9) for x in np.sort(18*h.min()/h)]
# a reversible transfer V: V'V = 1 and B V = c A. Then V'V = c^2 (cost) + (part that cannot be seen), and that part has at most 3 states
c2=1/h.max();rest=np.eye(4)-c2*A.conj().T@inv(B@B.conj().T)@A;R['states needed that cannot be seen']=dict(at_the_largest_c=int((np.linalg.eigvalsh(rest)>1e-9).sum()),at_a_smaller_c=int((np.linalg.eigvalsh(np.eye(4)-.9*c2*A.conj().T@inv(B@B.conj().T)@A)>1e-9).sum()),there_are=K.shape[1])
w,u=np.linalg.eigh(rest);V0=c2**.5*inv(B)@A+K@(np.sqrt(np.maximum(w,0))[:,None]*u.conj().T)[1:];R['a transfer exists']=dict(nothing_lost=bool(np.allclose(V0.conj().T@V0,np.eye(4))),outside_kept=bool(np.allclose(B@V0,c2**.5*A)))
# the same step seen after turning it over: any order of the three, and top and bottom exchanged
def act(p,swap):
    q=[*p] if not swap else [3+x for x in p];q=q+([3+x for x in p] if not swap else [*p]);P=np.zeros((64,64))
    for i in range(64):
        b=[(i>>(5-k))&1 for k in range(6)];P[int(''.join(str(b[q[k]]) for k in range(6)),2),i]=1
    even=sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))%2==0;N=np.zeros((8,8),complex);one=C.reshape(16,2);cells=np.zeros((8,8),complex);ax=[0,1,2,3]
    if swap:ax[0],ax[1]=1,0
    if not even:ax[2],ax[3]=ax[3],ax[2]
    T=one.conj().T@C.transpose(ax+[4]).reshape(16,2)# what this does to one new cell
    for i in range(8):
        b=[(i>>(2-k))&1 for k in range(3)]
        for j in range(8):
            d=[(j>>(2-k))&1 for k in range(3)];cells[j,i]=np.prod([T[d[k],b[p[k]]] for k in range(3)])
    return P,cells*(1 if even else -1),even!=swap# turning, not mirroring, if even and not exchanged, or odd and exchanged
G=[act(p,z) for p in permutations(range(3)) for z in(0,1)];R['the actions are consistent']=bool(all(np.allclose(P@B,B@N) for P,N,_ in G));O=[inv(A)@P@A for P,_,_ in G];R['old states too']=bool(all(np.allclose(P@A,A@o) for (P,_,_),o in zip(G,O)))
E=u[:,w>1e-9]
def fits(which):# how many independent ways the needed part and the part that cannot be seen can be matched, and is there one that is reversible?
    M=[(K.conj().T@N@K,E.conj().T@o@E) for (P,N,t),o in zip(G,O) if which(t)];rows=np.vstack([np.kron(np.eye(3),a)-np.kron(b.T,np.eye(3)) for a,b in M]);n=9-rk(rows);best=0
    if n:z=np.linalg.svd(rows)[2][9-n:].conj();best=max(rk(sum(x*k for x,k in zip(np.random.default_rng(1).normal(size=n),z)).reshape(3,3)),0)
    return dict(ways=n,states_matched=best,needed=3,trace_on_unseen=[round(float(np.trace(a).real),6) for a,_ in M],trace_on_needed=[round(float(np.trace(b).real),6) for _,b in M])
R['turned over, not mirrored']=fits(lambda t:t);R['mirrored as well']=fits(lambda t:True)
H=B.conj().T@A;R['the overlap step is the same turned and mirrored']=bool(all(np.allclose(N@H,H@o) for (P,N,t),o in zip(G,O)))
# a way out: seen in the mirror the part that cannot be seen changes its sign. So give that part a phase of a quarter turn, and let the mirror go with time run backwards (every amplitude conjugated)
rot=[(N,o) for (P,N,t),o in zip(G,O) if t];rng=np.random.default_rng(2);Y=rng.normal(size=(3,3));Kr=K.real if np.allclose(K.imag,0) else K;L=sum((Kr.conj().T@N@Kr)@Y@(E.conj().T@o@E).conj().T for N,o in rot)/len(rot);a,_,b=np.linalg.svd(L);L=a@b# matched to every turning, and reversible
W=Kr@L@np.diag(np.sqrt(w[w>1e-9]))@E.conj().T;V=c2**.5*inv(B)@A+1j*W;turned=all(np.allclose(N@V@np.linalg.inv(o),V) for N,o in rot);mir=[(N,o) for (P,N,t),o in zip(G,O) if not t];R['with the mirror and time run backwards together']=dict(all_real=bool(np.allclose(A.imag,0) and np.allclose(B.imag,0) and np.allclose(W.imag,0)),nothing_lost=bool(np.allclose(V.conj().T@V,np.eye(4))),outside_kept=bool(np.allclose(B@V,c2**.5*A)),same_when_turned=bool(turned),same_in_the_mirror=bool(all(np.allclose(N@V@np.linalg.inv(o),V) for N,o in mir)),same_in_the_mirror_with_time_backwards=bool(all(np.allclose(N@V.conj()@np.linalg.inv(o),V) for N,o in mir)))
json.dump(R,open(f'{HERE}/two_to_three.json','w'),indent=1);print(json.dumps(R,indent=1))
