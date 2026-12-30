"""One number: how much slower a second-hand relation is. Balanced rings, as full as they can be with +1 and -1; the waves that we see were made at
the very start, 55 steps before the end. Which slowness gives the measured color, and is five special?   python rings.py <places> wall|step
wall: k walls at once, k^4 times the barrier.  step: every further hand costs the same factor."""
import sys,json,itertools
import numpy as np
from scipy.optimize import brentq
def build(n,slow,rule='wall'):                                       # slow = (direct) / (second-hand); k walls at once have k^4 times the barrier (thin wall), so third-hand is slow^(80/15) times slower
    b=np.log(slow)/15;m=n//2;st=[s for s in itertools.product((-1,0,1),repeat=n) if s.count(1)==s.count(-1)==m];ix={};lv=st;L=[]
    while lv:
        nx=set()
        for s in lv:
            ix[s]=len(L);e=[]
            for i in range(n):
                for k in range(n):
                    if s[i]==1 and s[k]==-1:
                        h=min((i-k)%n,(k-i)%n);r=list(s);r[i]=r[k]=0;r=tuple(r);e.append((r,(np.exp(-b*(h**4-1)) if rule=='wall' else slow**(1.-h))));nx.add(r)
            L.append((s,e))
        lv=sorted(nx)
    return L,ix,len(st)
def sky(n,slow,rule='wall',N=55):
    L,ix,m=build(n,slow,rule);L=L[::-1];K=len(L);p=lambda s:K-1-ix[s];E=np.array([s.count(1) for s,_ in L],float);out=np.array([sum(r for _,r in e) for _,e in L]);P=np.zeros((K,K))
    for i,(s,e) in enumerate(L):
        for c,r in e:P[i,p(c)]+=r
    A=np.zeros((K,K))
    for i in range(1,K):
        w=P[i,:i]@A[:i];v=np.zeros(K)
        for j in range(1,i+1):v[j]=(E[i]*E[j]+w[j]+P[j,:j]@v[:j])/(out[i]+out[j]);A[i,j]=A[j,i]=v[j]
    n0=np.zeros(K);n0[K-m:]=1.;a,c=np.nonzero(P);r=P[a,c]
    def slope(n):
        M=E@n;I=A@n;d=I[a]-I[c];F=n@I;W=np.sum(r*n[a]*d*d);I1=-E*M+np.bincount(a,r*d,K);n1=P.T@n-out*n;d1=I1[a]-I1[c];S=-E@n1;return (np.sum(r*(n1[a]*d*d+2*n[a]*d*d1))/W+2*S/M)/M**2,M,F
    x,M,F=slope(n0);k=F/N;h=1e-5;f=lambda n:P.T@n-out*n;n2=n0+h*f(n0)+h*h/2*f(f(n0));y,M2,_=slope(n2);return 1+k*x,k*k*(y-x)/(h*M*M)
if __name__=='__main__':
    n=int(sys.argv[1]);rule=sys.argv[2];o={};X=np.geomspace(1.0001,2000 if n<7 else 300,46 if n<7 else 22);C=np.array([sky(n,x,rule)[0] for x in X]);i=int(np.argmin(C))
    print('ring of',n,rule,': reddest color %.4f, at second-hand %.0f times slower'%(C[i],X[i]),flush=True)
    for t in(.9728,.9682):
        for j in np.where((C[:-1]>t)!=(C[1:]>t))[0]:
            l=brentq(lambda l:sky(n,np.exp(l),rule)[0]-t,np.log(X[j]),np.log(X[j+1]),xtol=1e-4);c,ru=sky(n,np.exp(l),rule)
            if abs(ru)<.02:o.setdefault(str(t),[]).append([float(np.exp(l)),float(ru)]);print('   ring of',n,rule,': color %.4f if second-hand is %.0f times slower; the color then changes by %.4f per step'%(t,np.exp(l),ru),flush=True)
    json.dump(dict(reddest=[float(C[i]),float(X[i])],fits=o),open(f'ring_{n}_{rule}.json','w'),indent=1)
