"""Does GRUT's law contain or force a field with four derivatives? Needs GRUT_ON_PAPER as lib.py does. Under a minute.
1 what runs with light: the law alone, with an ordinary scalar planted, with a four-derivative scalar planted
2 the one scalar the law has, the common stretch of all lengths: does its answer go as 1/k^2 (two derivatives) or 1/k^4 (four)?
3 the sums, if active matter turns that one scalar into a four-derivative one"""
import os,sys;sys.path.insert(0,os.environ['GRUT_ON_PAPER']);sys.argv=['x','n']
import numpy as np,how_many as hm
g=hm.g;r=g.r
from sums import total,show
def scalar(o,q,p):# the plain scalar on the same places, cut into the same cells, and its square; with the change along the pitch
    Q,vol,(V,Z)=o['Q'],o['V'],o['VZ'];n=o['n'];G=np.transpose(np.linalg.inv(np.concatenate([Q,np.ones((len(Q),5,1))],2))[:,:4],(0,2,1));K=vol[:,None,None]*np.einsum('cia,cja->cij',G,G)
    x=Q-o['X'][V]   # the box each corner lies in
    def L(w):
        k=np.append(q[:3],1j*w);f=np.exp(1j*(x@k));b=np.exp(-1j*(x@k));A=np.zeros((n,n),complex);np.add.at(A,(V[:,:,None],V[:,None,:]),K*b[:,:,None]*f[:,None,:]);A=A/np.outer(m**.5,m**.5);return A if p==1 else A@A
    m=np.zeros(n);np.add.at(m,V,np.repeat(vol[:,None]/5,5,1));return L
def count(L,k,rad,N=16,h=1e-4):
    t=0
    for a in range(N):z=rad*np.exp(2j*np.pi*(a+.5)/N);w=k+z;t+=np.trace(np.linalg.solve(L(w),(L(w+h)-L(w-h))/2/h))*z/N
    return t.real
print('1. how many things run with light')
for n,s,k,rad in((8,1201,.4,.15),(12,1202,.4,.15),(16,1203,.4,.15),(8,1204,.8,.4)):
    law=hm.count(('same shape',n,s,k,rad))[-1].real;o=r.cells(n,s,r.EUC);u=np.random.default_rng(s).normal(size=3);u*=k/np.linalg.norm(u);q=np.append(u,0);a,b=(count(scalar(o,q,p),k,rad) for p in(1,2));print(f'   {n} places, wave {k}: the law {law:.3f} | with an ordinary scalar {law+a:.3f} | with one four-derivative scalar {law+b:.3f} | with 36 of them {law+36*b:.1f}')
print('2. a push that only stretches, against Einstein (two derivatives). Four derivatives would grow as 1/k^2')
for n,s in((12,1202),(16,1203)):
    o=r.cells(n,s,r.EUC);d=np.array([.36,.48,.0,.8]);R=[]
    for k in(.4,.2,.1,.05):
        q=k*d;T=(np.eye(4)-np.outer(d,d))[None];R.append(float(np.real(r.answer(o,q,T)[0][0,0]/(r.einstein(T,q,r.EUC)[0,0]*o['V'].sum()*r.FACTOR))))
    print(f'   {n} places, k = 0.4, 0.2, 0.1, 0.05:',np.round(R,5))
print('3. one four-derivative scalar, and any matter of the kinds in sums.py');sol=[(w,v,s) for v in range(0,200) for w in range(0,60) for s in range(0,60) if (lambda t:t[2]==t[3]==0)(total(end=w,force=v,scalar=s,four=1))]
print('   both curvature sums zero:',sol or 'no solution','|',show(total(end=48,force=12,four=1)))
