"""Does the extra change have to be a real particle?   python extra_change.py
A carrier is a small way of carrying things around. A change a leads from before to after (x -> a x) and back. As a carrier it is
X_a = [[0,-L_a^T],[L_a,0]] on the pair (before, after). Asked: does it respect the common sign J = L_u, and what else comes with it?"""
import json
import numpy as np
from signed_tables import A8 as M
import io,contextlib
with contextlib.redirect_stdout(io.StringIO()):import charges as c
n=8;L=np.einsum('ijk->ikj',M);O=np.zeros((n,n));J=np.block([[L[1],O],[O,L[1]]]);X=[np.block([[O,-L[a].T],[L[a],O]]) for a in range(n)];out={}
print('does a change keep the sign? single:',[bool(np.allclose(X[a]@J,J@X[a])) for a in(0,1)],' triple:',[bool(np.allclose(X[a]@J,J@X[a])) for a in range(2,8)],'; the triple turns it round:',all(np.allclose(X[a]@J,-J@X[a]) for a in range(2,8)))
K=[np.block([[t[1],O],[O,t[2]]]) for t in c.g]                                      # the ten ways of carrying around from charges.py
def span(S):u,s,v=np.linalg.svd(np.array([m.ravel() for m in S]),full_matrices=False);return [w.reshape(16,16) for w in v[s>1e-9*s[0]]]
def close(S):
    S=span(S)
    while True:
        T=span(S+[a@b-b@a for i,a in enumerate(S) for b in S[:i]])
        if len(T)==len(S):return T
        S=T
G=close(K+X[:2]);H=close(K+X[2:3]);print('carriers if only the single change is one:',len(G),'; all keep the sign:',all(np.allclose(m@J,J@m) for m in G));print('carriers if the extra one is let in as well:',len(H),'; of these keep the sign:',len(span([m-J@m@J for m in H])))
A=close(K+X[:3]);print('carriers if both are:',len(A),'; of these keep the sign:',len(span([m-J@m@J for m in A])));out.update(single=len(G),extra=len(H),both=len(A))
W=close(X[:2]);print('the single change by itself makes a group of size',len(W),'; it commutes with colour and the second charge:',all(np.allclose(w@k-k@w,0) for w in W for k in close([a@b-b@a for a in K for b in K])))
def op(v):return sum(x*k for x,k in zip(v,K))
sol=lambda s:np.linalg.lstsq(c.W.T,s,rcond=None)[0]@c.ce
Q=op(sol(c.q));T3=op(sol(c.a));Y=op(sol(c.b));print('first charge lies in that group:',len(span(W+[T3]))==len(W),'; second charge commutes with it:',all(np.allclose(Y@w,w@Y) for w in W))
e=np.zeros(16);e[8]=1;S=np.array([m@e for m in G]);r=np.linalg.matrix_rank(S,tol=1e-9);print('of the twelve, leave the unchanged state alone:',len(G)-r,'; do not:',r);out['leave']=int(len(G)-r)
# partners of the extra change: turn it with the single change, read the charges
V=span([X[a] for a in range(2,8)])
while True:
    U=span(V+[w@v-v@w for w in W for v in V])
    if len(U)==len(V):break
    V=U
B=np.array([v.ravel() for v in V]);ad=lambda q:np.array([[np.sum(b*(q@v-v@q)) for v in V] for b in V]);ev=np.linalg.eigvals(ad(Q)).imag;print('the extra change comes with partners: %d real parts, charges (both signs, three colours each):'%len(V),sorted({round(abs(x)*3) for x in ev}),'thirds')
s=L[2];lep=np.eye(8)[0];q=np.eye(8)[4];print('one and the same extra change: single -> triple',bool(np.linalg.norm((s@lep)[2:])>.9),', triple -> opposite triple',bool(np.linalg.norm((s@q)[2:])>.9));json.dump(out,open('extra_change.json','w'),indent=1)
