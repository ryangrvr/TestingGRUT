"""Why five looks, and how can several families share one space and time?   python clock.py"""
import json
import numpy as np
from scipy.linalg import expm
r=np.random.default_rng(0);out={};cr=lambda *s:r.normal(size=s)+1j*r.normal(size=s)
print('1. the review: at each look the changes leave alone all m x m tables; time of several facts, if every observer is to agree')
for m,parts in((2,32),(4,64),(8,128)):
    row=[]
    for k in range(1,m+1):
        v=cr(m,k);H=v@v.conj().T;A=expm(.4*(lambda a:a-np.trace(a)/m*np.eye(m))(cr(m,m)));d=np.linalg.det(H).real;d2=np.linalg.det(A@H@A.conj().T).real;row.append(np.linalg.matrix_rank(H,tol=1e-9)==m);assert abs(d-d2)<1e-6*max(1,abs(d))
    print('   %3d parts: facts needed until time begins: %d'%(parts,row.index(True)+1));out[str(parts)]=row.index(True)+1
v=np.array([1,0.]);w=np.array([1,1])/2**.5;A=np.diag([2,.5]);f=lambda a,b:np.linalg.det(np.outer(a,a)+np.outer(b,b));n=lambda a:a/np.linalg.norm(a);print('   two facts: %.4f; for a moving observer with their weights %.4f, if each is counted as one again %.4f (1/17=%.4f)'%(f(v,w),f(A@v,A@w),f(n(A@v),n(A@w)),1/17))
# ---- 2. several families: C^2 x C^N.  Links between the halves: eps x Y.  Who leaves all links alone? ------------------------------------------------------
eps=np.array([[0,1],[-1,0]])
def alone(Ys,N):
    d=2*N;B=np.eye(d*d).reshape(d*d,d,d);R=np.array([np.concatenate([(b.T@np.kron(eps,Y)+np.kron(eps,Y)@b).ravel() for Y in Ys]) for b in B]).T;return d*d-np.linalg.matrix_rank(R,tol=1e-8)
sy=lambda N:(lambda a:a+a.T)(cr(N,N));dg=lambda N:np.diag(cr(N))
print('2. turnings (complex numbers of them) that leave the links alone; 3 = one common space and time, 3 x families = one for each family')
print('   families | one link | two | three | four links, not lined up | four links that line up | links that need not be symmetric: one, two')
for N in(1,2,3,4):
    a=[alone([sy(N) for _ in range(k)],N) for k in(1,2,3,4)];l=alone([dg(N) for _ in range(4)],N);g=[alone([cr(N,N) for _ in range(k)],N) for k in(1,2)];print('      %d     |   %3d    | %3d |  %3d  |          %3d             |          %3d            |   %d, %d'%(N,*a,l,*g));out['families %d'%N]=[int(x) for x in a+[l]+g]
b=[sy(3) for _ in range(4)]
for y in b:y[2,:2]=0;y[:2,2]=0
print('   three families, the third does not mix with the two others: %d (two spaces)'%alone(b,3));out['third apart']=int(alone(b,3))
# with a link the time of two facts exists at any size
m=4;W=np.kron(eps,np.eye(2));B=np.eye(16).reshape(16,4,4);R=np.array([(q.T@W+W@q).ravel() for q in B]).T;u,s,vh=np.linalg.svd(R);nl=vh[(s>1e-9).sum():];a=sum(x*q.reshape(4,4) for x,q in zip(cr(len(nl)),nl));A=expm(.3*a);p,q=cr(4),cr(4);print('   sixty-four parts with one link: two facts have a time that all agree on: %.6f = %.6f'%(abs(p@W@q)**2,abs((A@p)@W@(A@q))**2))
# ---- 3. the other way: one step for all -----------------------------------------------------------------------------------------------------------------------
sg=np.array([[[1,0],[0,1]],[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]],complex)
def step(N):
    d=2*N;F=[np.kron(s_,np.eye(N)).ravel() for s_ in sg];Q=np.array(F).T;Pj=np.eye(d*d)-Q@np.linalg.pinv(Q);R=[]
    for z in range(d*d):
        for c in(1,1j):b=np.zeros((d,d),complex);b.flat[z]=c;R.append(np.concatenate([Pj@(b.conj().T@np.kron(s_,np.eye(N))+np.kron(s_,np.eye(N))@b).ravel() for s_ in sg]))
    R=np.array(R).T;R=np.vstack([R.real,R.imag]);return 2*d*d-np.linalg.matrix_rank(R,tol=1e-8)
print('3. if all families take the same steps, the turnings are (real numbers of them):',{N:int(step(N)) for N in(1,2,3)},' = 6 of space and time + 1 size + families^2 that only mix families');out['step']={str(N):int(step(N)) for N in(1,2,3)};json.dump(out,open('clock.json','w'),indent=1)
