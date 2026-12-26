"""Checks for INERTIA.md. Half a minute.
1. A law of chances whose steps can all be undone: growth is never followed by growth on average. Random laws, exactly.
2. The same steps taken as amplitudes: the size of a world of S cells that sees S writings in each unit of time."""
import numpy as np,json,os
from scipy.linalg import eigh,expm,eigh_tridiagonal
R={};rng=np.random.default_rng(5)
worst=-9
for _ in range(300):# any reversible law, any measured size: next growth times growth now, on average
    n=rng.integers(3,30);w=np.exp(3*rng.normal(size=(n,n)));w=w+w.T;w[rng.random((n,n))<.5]=0;w=np.triu(w,1);w=w+w.T+1e-9;p=np.exp(rng.normal(size=n));p/=p.sum();q=w/p[:,None];np.fill_diagonal(q,0);np.fill_diagonal(q,-q.sum(1));q/=abs(q).max();S=rng.normal(size=n)
    for t in(.1,1,10):
        u=expm(q*t);C=lambda k:(p*S*(np.linalg.matrix_power(u,k)@S)).sum()
        for k in(1,2,5):worst=max(worst,(2*C(k)-C(k+1)-C(k-1))/(C(0)-C(1)+1e-300))
R['1. largest (growth now x growth later) found, in units of the jitter']=float(worst)
L=2500;s=np.arange(1,L+1.)
def H(shares,price=0.):# steps of size j with the shares given; balance is exact, so the matrix is symmetric
    h=np.zeros((L,L));v=sum(j*j*x for j,x in shares.items())
    for j,x in shares.items():
        o=x/v/2*np.sqrt(s[:-j]*s[j:]);i=np.arange(L-j);h[i,i+j]-=o;h[i+j,i]-=o
    np.fill_diagonal(h,s*sum(x/v for x in shares.values())-price*s);return h
def run(h,start,T):
    e,V=h if isinstance(h,tuple) else eigh(h);a=V.T@start;o=[]
    for t in T:x=V@(np.exp(-1j*e*t)*a);P=abs(x)**2;assert P[-60:].sum()<1e-7,'ran into the edge';o.append((float((P*s).sum()),float(np.sqrt((P*s*s).sum()-(P*s).sum()**2))))
    return o
one=np.zeros(L);one[0]=1;T=(0,2,4,8,12)
R['2a. steps of 1, from one cell']={t:[round(m,6),1+t*t/2] for t,(m,_) in zip(T,run(H({1:1.}),one,T))}
G=np.exp(-(s-60)**2/4/8**2);G/=np.linalg.norm(G);k=run(H({1:.5,3:.5}),G,(0,2,4,6,8,10));m=[x for x,_ in k];R['2b. steps of 1 and 3, from about 60 cells: size, and second differences']=[[round(x,3) for x in m],[round(float(x),4) for x in np.diff(m,2)]]
P=np.exp(-(s-60)**2/4/8**2+1j*.4*s);P/=np.linalg.norm(P);k=run(H({1:1.}),P,np.arange(0,8));m=np.array([x for x,_ in k]);h=np.gradient(m)/m;R['2c. already growing: size, and (rate of growth)^2 x size']=[[round(float(x),1) for x in m],[round(float(x),3) for x in (h**2*m)[1:-1]]]
d=.1;n=5000;z=np.arange(1,n+1.);W=np.exp(-(z-10)**2/4/3**2);W/=np.linalg.norm(W);s=z;k=run(eigh_tridiagonal(z*(1-d),-np.sqrt(z[:-1]*z[1:])/2),W,np.arange(0,11));s=np.arange(1,L+1.);m=np.array([x for x,_ in k]);g=np.log(m[1:]/m[:-1]);R['2d. cells a tenth cheaper, from 10 cells at rest: size, its rate of growth, and where that should settle']=[[round(float(x),1) for x in m],[round(float(x),3) for x in g],round(float(np.sqrt(2*d-d*d)),3)]
A=np.zeros((400,400));i=np.arange(399);A[i,i+1]=s[:399]/2;A[i+1,i]=s[1:400]/2;np.fill_diagonal(A,-s[:400]);A[0,0]=-.5;u=expm(A*4);R['2e. the same steps as chances, from 60 cells: mean size later, if a last cell cannot go']=[60,round(float((u[59]*s[:400]).sum()),2)]
json.dump(R,open(os.path.dirname(os.path.abspath(__file__))+'/inertia.json','w'),indent=1);print(json.dumps(R,indent=1))
