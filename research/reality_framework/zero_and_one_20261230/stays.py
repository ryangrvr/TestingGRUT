"""What makes a distinction permanent?   python stays.py"""
import json
import numpy as np
from scipy.integrate import quad
from signed_tables import A8 as M
out={}
# ---- 1. the review's numbers ----------------------------------------------------------------------------------------
V=np.einsum('ijk->ijk',M).reshape(64,8)/8**.5;I=np.eye(8);A=np.kron(V,I)@V;B=np.kron(I,V)@V;PA,PB=A@A.T,B@B.T;Q=np.eye(512)-PA;K=Q@B
print('new way certified: false alarms %.0e; K^T K on the seven %.4f (15/16), on the one %.0e; from a split %.6f (105/128 = %.6f)'%(abs(Q@A).max(),(K.T@K)[3,3],(K.T@K)[0,0],np.trace(K.T@K)/8,105/128))
w,U=np.linalg.eigh(PA+PB);S=U[:,w>1e-9]@U[:,w>1e-9].T;EA,EB=.8*(S-PB),.8*(S-PA);r=lambda X:X@X.T/8;f=lambda E,X:float(np.trace(E@r(X)))
print('which way was it: right %.5f (21/32 = %.5f), wrong %.0e, undecided %.5f'%(f(EA,A),21/32,f(EB,A),1-f(EA,A)-f(EB,A)),'; allowed as a measurement:',np.linalg.eigvalsh(np.eye(512)-EA-EB).min()>-1e-9)
X=np.zeros((2,2));T=[]
for n in range(7):T.append(round(float(np.sqrt(max(np.linalg.det(X),0))),3));w,U=np.linalg.eigh(X);p=U[:,0];X=X+np.outer(p,p)
print('each new fact as different as possible: time',T)
# ---- 2. does word of a fact leave completely? a short flash at the origin, asked again at the origin much later ------------
b=lambda r:(1-r*r)**8 if r<1 else 0.
def back(n,t):                                                 # exact solution of the wave equation in n directions of space, u(0,t), first push b(r) at t=0
    if n==2:return quad(lambda r:b(r)*r/np.sqrt(t*t-r*r),0,min(1,t))[0]
    if n==1:return quad(b,0,min(1,t))[0]
    g=lambda s:s**(n-2)*b(s);h=1e-2;k=(n-3)//2
    for _ in range(k):g=(lambda q:lambda s:(q(s+h)-q(s-h))/(2*h)/s)(g)
    return g(t)
for n in(1,2,3,5,9):v=[back(n,t) for t in(3.,10.,100.)];print('%d directions of space: what is left at the place of the flash after 3, 10, 100 times its length: %s'%(n,'  '.join('%.1e'%x for x in v)),'<- leaves for good' if max(map(abs,v))<1e-12 else '');out[str(n)]=[float(x) for x in v]
# ---- 3. a record that goes out, in a closed ring and in the open -------------------------------------------------------------
def undone(L,steps,open_):                                     # a two-way thing marks a line of blank places; the marks move on by one place each step
    N=L if not open_ else L+steps+2;m=np.zeros(N,int);seen=[]
    for t in range(steps):m[0]^=1 if t==0 or (not open_ and t==L) else 0;seen.append(1. if not m.any() else 0.);m=np.roll(m,1)
    return seen
c,o=undone(50,120,False),undone(50,120,True);print('the two possibilities can be brought together again: closed ring of 50 places from step',(c.index(1.) if 1. in c else None),'; in the open:',('step %d'%o.index(1.)) if 1. in o else 'never')
json.dump(out,open('stays.json','w'),indent=1)
