"""The review's numbers: the signed comparison, the limit on place, the beam, and the curvature.   python review6.py"""
import itertools
import numpy as np
from islands_table import table
r=np.random.default_rng(0);I2=np.eye(2);e2=np.array([[0,1],[-1,0.]]);Om=np.block([[e2,0*e2],[0*e2,-e2]]);h=np.diag([1,1,-1,-1.]);d=np.zeros((4,)*4)
for p in itertools.permutations(range(4)):d[p]=np.linalg.det(np.eye(4)[list(p)])
d=d.ravel();b=np.einsum('ij,kl->ijkl',Om,Om).ravel();Ep,Em=[np.outer(d+s*b,d+s*b)/80 for s in(1,-1)];print('1. a true measurement:',np.linalg.eigvalsh(np.eye(256)-Ep-Em).min()>-1e-9)
for nm,x in(('timelike',0),('lightlike',np.pi/3),('spacelike',np.pi/2)):
    U,V=1j*I2,1j*np.exp(1j*np.pi/3)*np.diag([np.exp(1j*x),np.exp(-1j*x)]);A,B=[np.vstack([I2,w])/2**.5 for w in(U,V)];al=r.normal(size=(2,2))+1j*r.normal(size=(2,2));q,_=np.linalg.qr(al);A=A@q;t=np.einsum('i,j,k,l->ijkl',A[:,0],A[:,1],B[:,0],B[:,1]).ravel();pp,pm=[(t.conj()@E@t).real for E in(Ep,Em)];q0=abs(b@t)**2;mixed=.5*(abs(d@t)**2+q0)/40;print('   %-10s z=%+.3f, old clock %.4f, 1280 x chances %.3f : %.3f;  without interference both %.3f'%(nm,20*(pp-pm)/q0,np.linalg.det(A@A.conj().T+B@B.conj().T).real,1280*pp,1280*pm,1280*mixed))
print('2. best chance to find a single state in a cap of 30 degrees: %.6f'%(2*(np.pi/6-3**.5/4)/np.pi))
w=1.7;g=lambda s:np.exp(-s*s);psi=lambda t,x,y,z:np.array([g(t-z)*np.exp(-(x*x+y*y)/2/w/w),0]);phi=lambda t,x,y,z:np.array([0,g(t+z)]);sg=[I2,np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1])]
def div(f,X,k=1e-5):return sum((f(*(X+k*np.eye(4)[a])).conj()@sg[a]@f(*(X+k*np.eye(4)[a]))-f(*(X-k*np.eye(4)[a])).conj()@sg[a]@f(*(X-k*np.eye(4)[a]))).real/2/k for a in range(4))
X=np.array([0,w,0,0.]);print('3. two beams: each by itself loses %.0e and %.0e, both together %.6f (-2 e^-1/2 / w = %.6f)'%(abs(div(psi,X)),abs(div(phi,X)),div(lambda *q:psi(*q)+phi(*q),X),-2*np.exp(-.5)/w))
# ---- curvature: act or compare -------------------------------------------------------------------------------------------------------------------------------------------
n=64;S=table(n);k=np.arange(n)
def big(a):l=np.zeros((n,n));l[a^k,k]=S[a];return np.block([[np.zeros((n,n)),-l.T],[l,np.zeros((n,n))]])
Xs={a:big(a) for a in list(range(9))+[16,32]};eta=np.diag(np.tile(1-2.*((k>>5)&1),2))
def mean(m):
    for q in range(9):m=(m-Xs[q]@m@Xs[q])/2
    return m
def span(L):A=np.array([m.ravel() for m in L]);w_,U=np.linalg.eigh(A@A.T);q=w_>1e-9*w_[-1];return [v.reshape(128,128) for v in (U[:,q]/np.sqrt(w_[q])).T@A]
A=span([mean(r.normal(size=(128,128))) for _ in range(40)])
for nm,f in(('a change that acts',lambda a,x:a@x-x@a),('a pairing that is compared',lambda a,x:a.T@x+x@a)):
    row=[]
    for c in(16,32):
        R=np.array([np.concatenate([(a.T@eta+eta@a).ravel(),f(a,Xs[c]).ravel()]) for a in A]).T;w_,v=np.linalg.eigh(R.T@R);G=[sum(x*a for x,a in zip(q,A)) for q in v[:,w_<1e-8*w_[-1]].T];row.append((len(G),len(span([g-g.T for g in G if abs(g-g.T).max()>1e-9])),len(span([g+g.T for g in G if abs(g+g.T).max()>1e-9]))))
    print('4. %-28s tenth %s, eleventh %s'%(nm,row[0],row[1]))
