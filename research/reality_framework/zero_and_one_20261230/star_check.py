"""What matter at a place can say about the comparing, how two tied facts travel, and what an empty round space can do.   python star_check.py"""
import numpy as np
r=np.random.default_rng(1);h=np.diag([1,1,-1,-1.]);e2=np.array([[0,1],[-1,0.]]);O=np.zeros((2,2));J=np.block([[e2,O],[O,e2]]);B=[z*np.eye(16)[k].reshape(4,4) for k in range(16) for z in(1,1j)];cr=lambda *q:r.normal(size=q)+1j*r.normal(size=q)
R=np.array([np.concatenate([x for c in(b.conj().T@h+h@b,b@J-J@b.conj()) for x in(c.real.ravel(),c.imag.ravel())]) for b in B]).T;u,s,v=np.linalg.svd(R);T=np.array([sum(x*b for x,b in zip(q,B)) for q in v[(s>1e-9).sum():]]);F=np.vstack([np.eye(2),1j*np.eye(2)])/2**.5
K=lambda Z:np.array([[np.trace(Z.conj().T@h@a@b@Z).real for b in T] for a in T]);rk=lambda M:np.linalg.matrix_rank(M,tol=1e-9*np.linalg.norm(M))
print('a. how many of the ten the states at one place fix:',{n:int(rk(K(F@cr(2,n)))) for n in(1,2,4,16,32)},'| states that belong to no place (my first test):',{n:int(rk(K(cr(4,n)))) for n in(1,2,4,16)})
P=[np.eye(2),np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1.,-1])];tl=[z*p for p in P[1:] for z in(1,1j)]
def steps(n):                                                     # hermitian e with Re tr(A+ e rho) = 0 for all traceless A
    X=cr(2,n);rho=X@X.conj().T;M=np.array([[np.trace(a.conj().T@p@rho).real for p in P] for a in tl]);return 4-rk(M)
print('   directions of a step that they allow:',{n:int(steps(n)) for n in(1,2,4,16)},'(needed: 4)')
w=0
for _ in range(300):
    X=cr(2,2);pm=2*X@X.conj().T;adj=lambda m:np.array([[m[1,1],-m[0,1]],[-m[1,0],m[0,0]]]);w=max(w,abs(adj(pm)@X-2*np.linalg.det(X)*adj(X.conj().T)).max()/abs(pm).max())
X=cr(2,2);print('b. two facts tied together: what leaves the place on the way is (tie) x (the partner), to %.0e; without a tie it is'%w,round(abs(adj(2*np.outer(X[:,0],X[:,0].conj()))@X[:,0]).max(),12))
import sympy as sp
x,y=sp.symbols('x y',positive=True);f=1-2*x-y;b=(x-y)/f;dl=lambda q:sp.simplify((-x*sp.diff(q,x)+2*y*sp.diff(q,y))/q);print('c. round, empty: speed^2 falls with the power',sp.simplify(dl(b)-(-(x+2*y)/(x-y)-2*b))==0,'-> at least 1, so at twice the distance the speed is lower by at least %.2f in 100'%(100*(1-2**-.5)))
from scipy.integrate import quad
from mpmath import mp,mpf,quad as Q,sqrt,sin,cos,pi
mp.dps=30;c=mpf(299792458);G=mpf('6.6743e-11');m=G*mpf('1.98841e30')/c**2;R=mpf('6.957e8');a=mpf('5.7909e10');e=mpf('.20563');sec=180*3600/pi;u=m/R;ww=m/a/(1-e*e)
print('d. by the reviewer\'s integrals: light %.6f", Mercury %.6f" in 100 years'%((2*Q(lambda x:1/sqrt(1-2*u*(1+sin(x)+sin(x)**2)/(1+sin(x))),[0,pi/2])-pi)*sec,(Q(lambda x:1/sqrt(1-(6+2*e*cos(x))*ww),[0,2*pi])-2*pi)*sec*mpf(36525)/mpf('87.9691')))
f=(1+5**.5)/2;print('e. circles all around the closed order: 1+4 cos36 = %.4f = 2+sqrt5 = %.4f; 1+4 cos60 = %.0f; none: 5'%(1+2*f,2+5**.5,3))
