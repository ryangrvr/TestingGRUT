"""Places that may have any number of halves. For MOVING_NEIGHBOURS.md, sections 1 to 4. Exact, seconds.    python stock.py
1. shapes with the same mean cost and different fluctuations   2. who pays for halves   3. handing over halves is comparing two turns   4. what a spot costs"""
import numpy as np,itertools as it,math
from sympy.physics.wigner import wigner_6j
from sympy import Rational as Q
from scipy.linalg import expm
def shapes():
    n,N=4,8;S=[np.array([[0,1],[1,0]])/2,np.array([[0,-1j],[1j,0]])/2,np.diag([.5,-.5])]
    on=lambda a,i,v:np.moveaxis(np.tensordot(a,v.reshape((2,)*N),(1,i)),0,i).ravel()
    def net(p):
        v=np.zeros(2**N,complex)
        for s in it.product((0,1),repeat=n):
            b=[0]*N;g=1
            for i,x in enumerate(s):b[i]=x;b[n+p[i]]=1-x;g*=-1 if x else 1
            v[int(''.join(map(str,b)),2)]=g/4
        return v
    dot=lambda i,j,v:sum(on(a,i,on(a,j,v)) for a in S)
    def H(v,al,b):return al*sum(dot(i,n+i,v) for i in range(n))+b/n*(.75*n*v+2*sum(dot(i,j,v) for i in range(n) for j in range(i)))
    worst=0;out={}
    for al,b in((1.,0.),(1.,1.),(1.,-2.),(1.,4.),(.3,2.)):
        for p in it.permutations(range(n)):
            if any(p[i]==i for i in range(n)):continue
            v=net(p);h=H(v,al,b);m=np.vdot(v,h).real;var=np.vdot(h,h).real-m*m;c=[[int(p[i]==j)+int(p[j]==i) for j in range(n)] for i in range(n)];f=3/16*sum((2*b/n-al*c[i][j])**2 for i in range(n) for j in range(i));worst=max(worst,abs(var-f));two=sum(p[p[i]]==i for i in range(n))==n
            if (al,b)==(1.,1.):
                y=v.copy();t=0.;s=[]
                for _ in range(40):
                    k1=-1j*H(y,al,b);k2=-1j*H(y+.0125*k1,al,b);k3=-1j*H(y+.0125*k2,al,b);k4=-1j*H(y+.025*k3,al,b);y=y+.025/6*(k1+2*k2+2*k3+k4)
                out['two pairs' if two else 'one ring']=(round(m,6),round(var,6),round(abs(np.vdot(v,y))**2,4))
    print('1. fluctuation formula of the reviewer, largest miss over all networks without self-links and five laws %.0e'%worst);print('   mean, fluctuation squared, chance to be found again after time 1:',out)
def two(K,law,al,tau):# two places that share K halves on each side, all together zero. Basis: k halves at the first place, size s of all givers together
    B=[(k,s2) for k in range(K+1) for s2 in range(abs(2*k-K),K+1,2)];ix={x:i for i,x in enumerate(B)};H=np.zeros((len(B),)*2)
    for k in range(K+1):
        a,b=Q(k,2),Q(K-k,2);Ss=[s for kk,s in B if kk==k];Js=range(0,min(k,K-k)+1);U=np.array([[float((-1)**int(a+b+Q(s,2)+J)*math.sqrt((s+1)*(2*J+1))*wigner_6j(a,b,Q(s,2),b,a,J)) for J in Js] for s in Ss]);assert np.allclose(U@U.T,np.eye(len(Ss)),atol=1e-9)
        d=[al*sum(.5*J*(J+1)-(.25*q*(q+2) if law=='old' else 0.) for q in(k,K-k)) for J in Js];M=U@np.diag(d)@U.T
        for p,s in enumerate(Ss):
            for r,u in enumerate(Ss):H[ix[k,s],ix[k,u]]+=M[p,r]
    for k in range(K):# one half of each side goes from the second place to the first
        for s in range(K+1):
            if (k,s) in ix and (k+1,s) in ix:l=K-k;m=k-K/2;t=.5*(s/2-m)*(s/2+m+1)/math.sqrt((k+1)*(k+2)*l*(l+1));H[ix[k,s],ix[k+1,s]]-=tau*t;H[ix[k+1,s],ix[k,s]]-=tau*t
    w,v=np.linalg.eigh(H);p=np.zeros(K+1);[p.__setitem__(k,p[k]+v[i,0]**2) for i,(k,s) in enumerate(B)];return w[0],p
def compare(K):# the hand-over alone, in the sector where all givers are as large as they can be: which values does the comparison of the two turns take?
    M=np.zeros((K+1,)*2)
    for k in range(K):l=K-k;M[k,k+1]=M[k+1,k]=.5*math.sqrt((k+1)*l/((k+2)*(l+1)))
    return np.linalg.eigvalsh(M)
if __name__=='__main__':
    shapes()
    print('2. two places, K halves on each side in all. Chance that one place has everything, lowest state')
    for K in(4,8,12):print('   K',K,'| old law, hand-over 0.5: %.3f'%two(K,'old',1.,.5)[1][[0,-1]].sum(),'| paying only for being unsettled: %.3f'%two(K,'new',1.,.5)[1][[0,-1]].sum(),'shares',np.round(two(K,'new',1.,.5)[1],2))
    print('3. values of the comparison x1.x2 that a hand-over of halves can show, at fixed K:',{K:np.round(compare(K),3).tolist() for K in(1,2,4)},'largest for K=40: %.4f'%compare(40)[-1])
    print('4. n places that all differ, filled from the bottom: halves on each side in all, energy of motion',[(sum((k+1)**2 for k in range(m+1)),sum(k*(k+1)**2 for k in range(m+1)),sum(k*(k+2)*(k+1)**2 for k in range(m+1))/2) for m in(1,2,4,6,9)])
