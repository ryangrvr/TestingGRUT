"""Does the way in which a balanced world gets to zero leave its mark in the sky?   python history.py
Groups of j plus and j minus; a group loses a pair at rate j^2 in its own time t. Growth counts dN = M^2 dt/k, M = pairs left (energy ~ M, H^4 ~ M^2).
So the growth still to come is F = (1/k) Int M(t)^2 dt, with M(t) = Sum n_j u_j(t), u_j the mean of a group that starts with j. Exact for many groups.
A_ij = Int u_i u_j dt follows from u_j' = j^2 (u_(j-1) - u_j)."""
import json
import numpy as np
from scipy.optimize import minimize
J=30;A=np.zeros((J+1,J+1))
for i in range(1,J+1):
    for j in range(1,J+1):A[i,j]=(i*j+i*i*A[i-1,j]+j*j*A[i,j-1])/(i*i+j*j)
q=np.arange(J+1.)
print('against the review: s^2 %.3f (1/2), s d %.3f (8/5), d^2 %.3f (13/10)'%(A[1,1],2*A[1,2],A[2,2]))
def look(n):
    """what a place sees now: variance of the clock per step D (k=1), M, S2, F"""
    M=q@n;a=A@n;I=np.zeros(J+1);I[1:]=a[1:]-a[:-1];return 4*np.sum(q*q*n*I*I)/M**2,M,(q*q)@n,n@a
def slope(n,h=1e-5):                                     # (color-1) x (steps still to come)
    r=q*q*n;d=-r;d[:-1]+=r[1:];a,b=look(n+h*d),look(n-h*d);D,M,S,F=look(n);return F*(np.log(a[0])-np.log(b[0]))/(2*h)/M**2
def G(n):D,M,S,F=look(n);return D*S/M**2                 # 1 if only the number left counts
n=np.zeros(J+1);n[1]=n[2]=1.;print('one and two pairs, equally many: clock variance x hits = %.5f (85/81 = %.5f)'%(G(n),85/81))
out={}
print('(color-1) x steps left, all groups alike at the start:');
for j in(1,2,3,5,10,30):n=np.zeros(J+1);n[j]=1;s=slope(n);out[f'all {j}']=float(s);print('   groups of',j,': %.3f'%s,' color with 55 steps left %.4f'%(1+s/55))
# ---- the reddest and the bluest of all arrangements: every arrangement of groups up to 30, by chance and then downhill ---
rng=np.random.default_rng(8);S=[];lo=9
def rand():
    y=np.zeros(J+1);k=rng.integers(1,8);j=rng.choice(np.arange(1,J+1),k,replace=False,p=(1/np.arange(1,J+1.))/np.sum(1/np.arange(1,J+1.)));y[j]=np.exp(rng.normal(0,4,k));return y/y.max()
Y=[rand() for _ in range(60000)];S=np.array([slope(y) for y in Y]);g=np.array([G(y) for y in Y])
def polish(f,y,sign):
    on=np.where(y>0)[0]
    def c(p):z=np.zeros(J+1);z[on]=np.exp(np.clip(p-p.max(),-40,0));return sign*f(z)
    r=minimize(c,np.log(y[on]),method='Nelder-Mead',options=dict(maxfev=800));z=np.zeros(J+1);z[on]=np.exp(np.clip(r.x-r.x.max(),-40,0));return f(z),z
for nm,f,v,sg in(('reddest',slope,S,1),('bluest',slope,S,-1),('largest clock factor',G,g,-1)):
    c=sorted((polish(f,Y[i],sg) for i in np.argsort(sg*v)[:12]),key=lambda u:sg*u[0])[0];w={int(j):round(float(c[1][j]),4) for j in np.where(c[1]>1e-4)[0]};out[nm]=[float(c[0]),w];print(nm,'%.4f'%c[0],'at groups',w)
print('of 60000 arrangements below -1/2:',int((S<-.5-1e-6).sum()),'; lowest that is not all single pairs: %.4f'%min(s for s,y in zip(S,Y) if y[2:].sum()>1e-3*y.sum()))
for t in(.0318,.0272):print('color %.4f needs at most %.1f steps left, energy scale at most %.1g GeV'%(1-t,.5/t,1e16*np.exp(.5/t-55.5)))
# ---- pairs with two speeds: what I had said is not so ---------------------------------------------------------------------
def two(B,m,x=0.):                                       # A=1 fast pairs (speed 1), B slow ones (speed m), at own time x
    n=np.array([np.exp(-x),B*np.exp(-m*x)]);l=np.array([1,m]);K=1/(l[:,None]+l[None]);I=K@n;M=n.sum();return 4*np.sum(l*n*I*I)/M**2,M,n@K@n
def red(B,m):h=1e-4;a,b=two(B,m,h),two(B,m,-h);D,M,F=two(B,m);s=(np.log(a[0])-np.log(b[0]))/(2*h)/M**2;q=[(np.log(two(B,m,x+h)[0])-np.log(two(B,m,x-h)[0]))/(2*h)/two(B,m,x)[1]**2 for x in(-1e-2,1e-2)];return F*s,F*F*(q[1]-q[0])/2e-2/M**2
print('two speeds, a little apart (slow = 0.7, equally many): %.3f'%red(1.,.7)[0])
for t in(.0318,.0272):
    for B in(.1,.03,.01,.003):
        L=np.linspace(-20,-.5,3000);v=np.array([red(B,np.exp(l))[0] for l in L])+t*55;i=np.where((v[:-1]<0)!=(v[1:]<0))[0]
        if len(i)==0:print('color %.4f with %g slow for 100 fast: not reached with 55 steps left (at best %.4f)'%(1-t,100*B,1+(v.min()-t*55)/55));continue
        m=np.exp(L[i[-1]]);h,ru=red(B,m);F=two(B,m)[2];fast=.5/F*55;print('color %.4f, 55 steps left: %g slow for 100 fast, slow ones at %.1e of the speed; the fast stage has %.1f steps left; change of color per step %.5f'%(1-t,B*100,m,fast,ru/55**2));out[f'two speeds {t} {B}']=[float(m),float(fast),float(ru/55**2)]
json.dump(out,open('history.json','w'),indent=1)
