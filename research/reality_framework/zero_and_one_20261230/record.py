"""Writing, undoing, and what our own split writes down.   python record.py"""
import itertools,json
import numpy as np
from signed_tables import A8 as M
out={};I2=np.eye(2)
# ---- 1. write a tag on a travelling pulse, undo it when it is back -------------------------------------------------------------
print('overlap of tags | seen after it left | told apart | after exact undoing | undone, but one copy stayed inside')
for g in(1.,.6,0.):
    s=np.sqrt(1-g*g);R=np.array([[g,-s],[s,g]]);W=np.kron(np.diag([1,0]),np.eye(4))+np.kron(np.diag([0,1]),np.kron(R,I2));C=np.kron(np.diag([1,0]),np.eye(4))+np.kron(np.diag([0,1]),np.kron(I2,[[0,1],[1,0]]))
    p=np.kron([1,1],np.kron([1,0],[1,0]))/2**.5;vis=lambda q:2*abs(np.trace((q.reshape(2,4)[:1].T@q.reshape(2,4)[1:].conj())));print('  %.1f | %.2f | %.2f | %.2f | %.2f'%(g,vis(W@p),s,vis(W.T@W@p),vis(W.T@C@W@p)))
# ---- 2. our split: what does one part know of another? ----------------------------------------------------------------------------
def prod(t):
    if t==1:return np.eye(8)
    a,b=prod(t[0]),prod(t[1]);x=np.tensordot(a,M,(-1,0));k=x.ndim;x=np.tensordot(x,b,(k-2,b.ndim-1));return np.moveaxis(x,a.ndim-1,-1)
def state(t):p=prod(t)[...,0];return p/np.linalg.norm(p)
def seen(s,i,j,x):                                             # what is in j if i is found to be x
    m=np.moveaxis(s,(i,j),(0,1)).reshape(8,8,-1);q=np.tensordot(np.conj(x),m,(0,0));q=q@q.conj().T;return q/np.trace(q).real
apart=lambda a,b:abs(np.linalg.eigvalsh(a-b)).sum()/2
e=np.eye(8);r=np.random.default_rng(0);O=np.linalg.qr(r.normal(size=(8,8)))[0]
for name,t,ij in(('two parts',(1,1),(0,1)),('three parts',((1,1),1),(0,1)),('three parts, the other one',((1,1),1),(0,2)),('six, one step away',(((((1,1),1),1),1),1),(0,1)),('six, two steps away',(((((1,1),1),1),1),1),(0,2)),('six, three',(((((1,1),1),1),1),1),(0,3)),('six, four',(((((1,1),1),1),1),1),(0,4))):
    s=state(t);a,b=O[0],O[1];w=[(a+1j*b)/2**.5,(a-1j*b)/2**.5];v=(apart(seen(s,*ij,a),seen(s,*ij,b)),apart(seen(s,*ij,w[0]),seen(s,*ij,w[1])));print('   %-27s which of two things: %.3f   which way round: %.3f'%((name,)+v));out[name]=v
# ---- 3. six ends without names --------------------------------------------------------------------------------------------------------
ix=np.array([np.unravel_index(k,(8,)*6) for k in range(8**6)]);ok=(np.bitwise_xor.reduce(ix,1)==0);P=list(itertools.permutations(range(6)))
def orbit(t):
    s=np.sign(np.round(state(t)*8**2.5,6)).astype(np.float32);return np.unique(np.array([np.transpose(s,p).ravel()[ok] for p in P]),axis=0)
A=orbit((((1,1),(1,1)),(1,1)));B=orbit((((((1,1),1),1),1),1));N=A.shape[1];G=lambda X,Y:(X@Y.T).astype(float)/N
rk=lambda g:int((np.linalg.eigvalsh(g)>1e-6).sum());AB=np.r_[A,B];a,b,ab=rk(G(A,A)),rk(G(B,B)),rk(G(AB,AB));print('six ends, names erased: arrangements %d and %d; room taken by the first %d, by the second %d, by both %d'%(len(A),len(B),a,b,ab));out['ranks']=[len(A),len(B),a,b,ab]
w,U=np.linalg.eigh(G(AB,AB));k=w>1e-6;c=U[:,k]*np.sqrt(w[k]);cA,cB=c[:len(A)],c[len(A):];rA,rB=cA.T@cA/len(A),cB.T@cB/len(B)
def null(q):w,U=np.linalg.eigh(q);return U[:,w<1e-9]
KA,KB=null(rB),null(rA);print('   directions that only the first has %d, only the second %d; angle between them, largest cosine %.3f'%(KA.shape[1],KB.shape[1],np.linalg.svd(KA.T@KB,compute_uv=False).max() if KA.size and KB.size else 0))
sq=lambda q:(lambda w,U:(U*np.sqrt(np.clip(w,0,None)))@U.T)(*np.linalg.eigh(q));F=np.linalg.svd(sq(rA)@sq(rB),compute_uv=False).sum();d=abs(np.linalg.eigvalsh(rA-rB)).sum()/2
print('   if only the first is ever named: %.4f of its cases; only the second: %.4f; failures at least %.4f; best guess when errors are allowed %.4f'%(np.trace(KA.T@rA@KA),np.trace(KB.T@rB@KB),F,(1+d)/2));out['six']=[float(np.trace(KA.T@rA@KA)),float(np.trace(KB.T@rB@KB)),float(F),float((1+d)/2)]
json.dump(out,open('record.json','w'),indent=1)
