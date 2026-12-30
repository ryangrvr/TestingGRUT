"""Do relations make motion, and does motion make geometry?   python motion.py"""
import itertools,json
from collections import Counter
import numpy as np
from signed_tables import A8 as M
out={}
def prod(t):
    if t==1:return np.eye(8)
    a,b=prod(t[0]),prod(t[1]);x=np.tensordot(a,M,(-1,0));k=x.ndim;x=np.tensordot(x,b,(k-2,b.ndim-1));return np.moveaxis(x,a.ndim-1,-1)
def state(t):p=prod(t)[...,0];return p/np.linalg.norm(p)
def red(s,A):m=np.moveaxis(s,A,range(len(A))).reshape(8**len(A),-1);return m@m.T
def seen(s,i,j,x):m=np.moveaxis(s,(i,j),(0,1)).reshape(8,8,-1);q=np.tensordot(np.conj(x),m,(0,0));q=q@q.conj().T;return q/np.trace(q).real
apart=lambda a,b:abs(np.linalg.eigvalsh(a-b)).sum()/2
spec=lambda r:sorted(Counter(np.round(np.linalg.eigvalsh(r)*8**round(np.log(len(r))/np.log(8)),6)+0.).items(),reverse=True)
e=np.eye(8);w=[(e[0]+1j*e[1])/2**.5,(e[0]-1j*e[1])/2**.5];s4=state((((1,1),1),1))
print('1. four ends (the review): same distance, same cut')
for n,i in(('a,d',0),('b,d',1)):r=red(s4,(i,3));q=np.linalg.eigvalsh(r);q=q[q>1e-12];print('   %s: signs told apart %.4f; 64 x eigenvalues %s; bits %.4f; purity x256 %.3f'%(n,apart(seen(s4,3,i,w[0]),seen(s4,3,i,w[1])),spec(r),-(q*np.log2(q)).sum(),256*(r*r).sum()))
V=np.einsum('ijk->ijk',M).reshape(64,8)/8**.5;C=np.diag([1.]+[-1]*7);P=np.kron(C,np.eye(8))@V@V.T@np.kron(C,np.eye(8));sg=red(s4,(1,3));print('2. the state of b,d is 1/128 + P/16 with P a projector on eight: %.0e'%abs(sg-np.eye(64)/128-P/16).max())
s=e[0];s=np.kron(s,s);v=V[:,0];U=lambda t:np.eye(64)+(np.exp(1j*np.log(9)*t)-1)*P;print('   its motion, share changed at the most: %.4f (7/16=%.4f)'%(max(1-abs(s@U(t)@s)**2 for t in np.linspace(0,3,3001)),7/16))
# ---- 3. all paths: what does the next one along a path keep? --------------------------------------------------------------------------------
v3=V.reshape(8,8,8);F=[lambda X:np.einsum('acx,xy,bcy->ab',v3,X,v3),lambda X:np.einsum('cax,xy,cby->ab',v3,X,v3)]
O=np.linalg.qr(np.random.default_rng(0).normal(size=(8,8)))[0];X=(np.outer(O[1],O[0])-np.outer(O[0],O[1]))
print('3. every path of k steps, left or right at each: signs told apart, times 2^k -> how many paths')
for k in range(1,9):
    c=Counter()
    for wd in itertools.product((0,1),repeat=k):
        Y=1j*X
        for f in wd:Y=F[f](Y)
        c[round(float(abs(np.linalg.eigvalsh(Y)).sum()/2*2**k),4)]+=1
    print('   k=%d: %s'%(k,dict(sorted(c.items()))));out['k%d'%k]={str(a):b for a,b in c.items()}
print('   all pairs of ends in six trees of six or seven ends, spectrum against the two formulas:')
def kinds(k):z=2.**-k;a=Counter();[a.update({round(x,6):n}) for x,n in((1+28*z,1),(1+4*z,28),(1-4*z,35))];b=Counter();[b.update({round(x,6):n}) for x,n in((1+14*z,8),(1-2*z,56))];return a,b
def paths(t):                                                  # vertices between two ends
    L=[];
    def go(t,p):
        if t==1:L.append(p);return
        go(t[0],p+(0,));go(t[1],p+(1,))
    go(t,());return L
def between(p,q):m=next(i for i in range(9) if p[i]!=q[i]);return (len(p)-m-1)+(len(q)-m-1)+(1 if m>0 else 0)
n=Counter()
for t in((((1,1),(1,1)),(1,1)),((((1,1),1),1),(1,1)),(((((1,1),1),1),1),1),((1,((1,1),1)),(1,1)),(((1,1),(1,1)),((1,1),1)),((1,(1,(1,1))),((1,1),1))):
    s=state(t);L=paths(t)
    for i,j in itertools.combinations(range(len(L)),2):
        k=between(L[i],L[j]);q=Counter({a:b for a,b in((round(float(x),4),c) for x,c in spec(red(s,(i,j))))});A,B=[Counter({round(a,4)+0.:b for a,b in z.items()}) for z in kinds(k)];n[(k,'straight' if q==A else 'turned' if q==B else 'NEITHER')]+=1
print('  ',dict(sorted(n.items())));out['pairs']={str(a):b for a,b in n.items()}
# ---- 4. is the motion local? ---------------------------------------------------------------------------------------------------------------------
print('4. three ends together: how much of what moves them joins two, and how much all three at once')
for nm,t,A in(('six, one of each pair',(((1,1),(1,1)),(1,1)),(0,2,4)),('seven, spread',(((1,1),(1,1)),((1,1),1)),(1,3,5)),('seven, in a row',((1,(1,(1,1))),((1,1),1)),(1,2,4)),('eight, every other',(((1,1),(1,1)),((1,1),(1,1))),(1,3,5)),('eight, far',(((1,1),(1,1)),((1,1),(1,1))),(0,3,6))):
    s=state(t);r=red(s,A);q,U=np.linalg.eigh(r);L=paths(t)
    if q[0]<1e-10:print('   %-22s only %d of 512 occupied: no motion defined on the rest'%(nm,(q>1e-10).sum()));continue
    K=-(U*np.log(q))@U.T;K-=np.trace(K)/512*np.eye(512);T=K.reshape((8,)*6);N={}
    for S_ in itertools.chain.from_iterable(itertools.combinations(range(3),z) for z in range(4)):
        m=T;d=3
        for z in sorted(set(range(3))-set(S_),reverse=True):m=np.trace(m,axis1=z,axis2=z+d)/8;d-=1
        N[S_]=float((m*m).sum())*8**(3-len(S_)) if d else float(m*m)*512
    w={S_:sum((-1)**(len(S_)-len(R))*N[R] for R in N if set(R)<=set(S_)) for S_ in N};tot=sum(w.values());print('   %-22s pairs %s; all three %.3f'%(nm,', '.join('%d steps %.3f'%(between(L[A[a]],L[A[b]]),w[(a,b)]/tot) for a,b in((0,1),(0,2),(1,2))),w[(0,1,2)]/tot));out[nm]=[w[x]/tot for x in((0,1),(0,2),(1,2),(0,1,2))]
json.dump(out,open('motion.json','w'),indent=1)
