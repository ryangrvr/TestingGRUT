"""Two meet, and the third is what they make. Checks of the review, the memory of a relation, and what real light in the burst does.   python third.py"""
import json,itertools
import numpy as np
from scipy.integrate import solve_ivp
out={}
# ---- 1. the review's numbers with my own code -------------------------------------------------
def waves(p,s,x0):                                       # canonical field: u'' + (3-e+d) u' + (k/aH)^2 u = 0 on O ~ x^-q
    q=1/(p-1);eps=lambda x:q/(2*x*(1+s*x**q));e2=lambda x:(q+1)/x-2*eps(x)
    lnH=lambda x:-.5*np.log(s+x**-q)
    def power(N0,tensor):                                # wave that crosses the edge at x0-N0
        xc=x0-N0;L=np.log(400.);d=lambda N:0. if tensor else e2(xc-N)
        k=lambda N:np.exp(-N+lnH(xc)-lnH(xc-N))
        A=lambda N:np.exp(-N)*(1 if tensor else np.sqrt(eps(xc)/eps(xc-N)))
        def f(N,y):u=y[0]+1j*y[1];w=y[2]+1j*y[3];a=-(3-eps(xc-N)+d(N))*w-k(N)**2*u;return[w.real,w.imag,a.real,a.imag]
        N=-L;u=A(N)*(1+1j/k(N));w=u*(-1-(0 if tensor else e2(xc-N)/2)-1j*k(N)/1.)
        r=solve_ivp(f,(-L,14),[u.real,u.imag,w.real,w.imag],rtol=1e-10,atol=1e-13,method='DOP853');u=r.y[0,-1]**2+r.y[1,-1]**2
        return np.log(u)+2*lnH(xc)-(0 if tensor else np.log(8*eps(xc)))
    h=.25;P=[power(i*h,False) for i in(-1,0,1)];t=power(0,True);dk=lambda i:0
    X=[i*h+lnH(x0-i*h) for i in(-1,0,1)];return 1+(P[2]-P[0])/(X[2]-X[0]),16*np.exp(t-P[1])/8
for p,x0 in((2,55.895),(3,55.96)):
    r=json.load(open('law.json'))[f'{p} meet, S0=1'];n,t=waves(p,1,r['steps']);out[f'waves {p}']=(float(n),float(t));print(p,'meet: color %.5f ripples %.5f'%(n,t))
for p in(2,3):                                           # how long the pure law can look like light
    q=1/(p-1);x=np.geomspace(1e-4,5,400001);e=q/(2*x*(1+x**q));print(p,'meet: steps within a tenth of light: %.5f, bound %.5f'%(np.interp(-1.8,-e,x)-np.interp(-2.2,-e,x),5/99/(p-1)))
Y=lambda z:(z/(z+2))**2
s=solve_ivp(lambda N,z:z*z*(1-Y(z)),(0,3),[2+2*2**.5],rtol=1e-12,atol=1e-13,dense_output=True);N=np.linspace(0,3,300001);out['to 99% light']=float(np.interp(.99,Y(s.sol(N)[0]),N));print('from the end of the burst to 99% light:',round(out['to 99% light'],5),'steps')
# ---- 2. what a relation can hold ----------------------------------------------------------------
H=lambda M:float(-sum(v*np.log2(v) for v in np.linalg.eigvalsh(M) if v>1e-12))
pt=lambda R,k:np.einsum('ijkj->ik' if k==0 else 'jijk->ik',R.reshape(2,2,2,2))
b=np.array([[1,0,0,1],[1,0,0,-1],[0,1,1,0],[0,1,-1,0]])/2**.5;B=[np.outer(v,v) for v in b]
same=max(np.abs(pt(x,k)-np.eye(2)/2).max() for x in B for k in(0,1));print('four pasts, parts look the same to',same,'; held by the relation',H(sum(B)/4)-np.mean([H(x) for x in B]),'bits')
rng=np.random.default_rng(0);worst=0
for _ in range(2000):                                    # a relation never holds more than its two parts leave open
    v=rng.normal(size=4)+1j*rng.normal(size=4);v/=np.linalg.norm(v);R=np.outer(v,v.conj());worst=max(worst,abs((H(pt(R,0))+H(pt(R,1)))-2*H(pt(R,0))))
print('pure pair: held = 2 x what one part leaves open, to',round(worst,9))
h2=lambda p:0. if p in(0,1) else -p*np.log2(p)-(1-p)*np.log2(1-p)
print('a third that only holds: disorder in it -> bits kept',{p:round(1-h2(p),3) for p in(0,.1,.25,.5)})
json.dump(out,open('third.json','w'),indent=1)
