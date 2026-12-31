"""The review's numbers on gravity, on distance from time, and on places from responses.   python review5.py"""
import numpy as np
from scipy.linalg import expm
G=6.674e-11;hb=1.0546e-34;m=1e-14;d=2e-4;k=G*m*m/hb/d
for nm,A,B in(('A',[(-.5,0,0),(.5,0,0)],[(-.5,1,0),(.5,1,0)]),('B',[(-.5,0,0),(.5,0,0)],[(-.5,.75**.5,.5),(-.5,.75**.5,-.5)])):
    q=np.array([[1/np.linalg.norm(np.subtract(a,b)) for b in B] for a in A]);D=q[0,0]+q[1,1]-q[0,1]-q[1,0];print('1. arrangement %s: distances %s, tied after 5 s: %.6f, fully after %s s'%(nm,np.round(np.sort(1/q.ravel()),4).tolist(),abs(np.sin(k*5*D/2)),'%.3f'%(np.pi/k/D) if abs(D)>1e-12 else 'never'))
x=np.linspace(0,8,800001);f=lambda p:x[np.argmax(p>=.5*p.max())]/2**.5;a,c=f(.5*np.sin(x[x<=np.pi/2+.01])**2),f(np.sin(x[x<=np.pi+.01]/2)**4);print('2. three in a row: times %.6f, %.6f, and straight through %.6f -> %.2f percent longer than the two together'%(a,a,c,100*(c/2/a-1)))
for n in(4,8,16):t=np.array([[0 if i==j else np.pi*4.**(int(i^j).bit_length()-1) for j in range(n)] for i in range(n)]);J=np.eye(n)-1/n;w=np.linalg.eigvalsh(-.5*J@t**2@J);print('   branching law, %2d ends: directions needed %d'%(n,(w>1e-6*w.max()).sum()))
r=np.random.default_rng(5);X=r.normal(size=(4,3))*.8+np.array([[0,0,0],[1.4,0,0],[0,1.5,0],[0,0,1.6]]);R=[expm((lambda v:np.array([[0,-v[2],v[1]],[v[2],0,-v[0]],[-v[1],v[0],0]]))(r.normal(size=3))) for _ in X]
def T(i,j):y=X[i]-X[j];s=np.linalg.norm(y);n=y/s;return R[i].T@(np.eye(3)-3*np.outer(n,n))@R[j]/s**3
def read(M):s=np.linalg.norm(M)/6**.5;W=M/s;return s**(-1/3),.5*W@(3*np.eye(3)-W.T@W),s**(-2/3)*(W@W.T-np.eye(3))/3
def guess(t):
    (l,Q,D),(_,Q2,D2),(_,Q3,D3)=read(t[0,1]),read(t[0,2]),read(t[0,3]);u=D[:,np.argmax(np.diag(D))];u=u/np.linalg.norm(u);xs=[]
    for k_,Dk in((2,D2),(3,D3)):rb,_,Db=read(t[1,k_]);ra=read(t[0,k_])[0];F=D+Dk-Q@Db@Q.T;xs.append((F@u-(l*l+ra**2-rb**2)*u/2)/l)
    y=xs[1]-xs[0];s=np.linalg.norm(y);n=y/s;return Q2.T@(np.eye(3)-3*np.outer(n,n))@Q3/s**3,Q@read(t[1,2])[1]@Q2.T
t={(i,j):T(i,j) for i in range(4) for j in range(4) if i<j};p,c=guess(t);z=np.array([[0,-1,0],[1,0,0],[0,0,1.]]);t2=dict(t);t2[0,1]=t[0,1]@z;_,c2=guess(t2);print('3. a new set of four places: the hidden response foretold to %.0e; loop closes to %.0e, with one link twisted it misses by %.4f'%(np.linalg.norm(p-t[2,3])/np.linalg.norm(p),np.linalg.norm(c-np.eye(3)),np.linalg.norm(c2-np.eye(3))))
