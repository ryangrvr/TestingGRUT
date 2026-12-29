"""One equation for the strength of a force, from the first sentence alone: a cut through an empty world must weigh nothing. For THE_CHAIN.md, link 4. Seconds.
python strength.py"""
import numpy as np,itertools as it,math,sys
from fractions import Fraction as F
from scipy.optimize import brentq
def roots(kind,n):# simple roots, positive roots and half their sum, with the length of a long root squared 2. Then C2 of the vector of SU(n) is (n^2-1)/n, twice the usual one
    def v(*p):x=[F(0)]*(n if kind!='A' else n+1);[x.__setitem__(i,F(s)) for i,s in p];return tuple(x)
    if kind=='A':R=[v((i,1),(j,-1)) for i in range(n+1) for j in range(i+1,n+1)];S=[v((i,1),(i+1,-1)) for i in range(n)]
    if kind=='D':R=[v((i,1),(j,s)) for i in range(n) for j in range(i+1,n) for s in(1,-1)];S=[v((i,1),(i+1,-1)) for i in range(n-1)]+[v((n-2,1),(n-1,1))]
    return S,R
def kinds(kind,n,top):# every kind of label up to a cost: how many ways it has, and its cost C2 in the usual unit
    S,R=roots(kind,n);dot=lambda a,b:sum(x*y for x,y in zip(a,b));G=np.array([[float(dot(a,b)) for b in S] for a in S]);W=np.linalg.inv(G);Sf=np.array([[float(x) for x in s] for s in S]);fund=W@Sf;Rf=np.array([[float(x) for x in r] for r in R]);rho=Rf.sum(0)/2;out=[];seen={(0,)*n};todo=[(0,)*n]
    while todo:
        m=todo.pop();l=np.array(m)@fund;c=(l@l+2*l@rho)/2
        if c>top:continue
        out.append((float(np.prod((Rf@(l+rho))/(Rf@rho))),float(c)))
        for i in range(n):
            k=tuple(a+(j==i) for j,a in enumerate(m))
            if k not in seen:seen.add(k);todo.append(k)
    return np.array(out)
x=math.exp(-math.pi);wall=1/(1-x)**2-1;need=1/wall
if __name__=='__main__':
    print('a wall of a cut weighs %.4f by its sizes alone. What else stands on it has to bring a factor %.3f'%(wall,need));Z={}
    for nm,k,n in(('SU(2)','A',1),('SU(3)','A',2),('SU(5)','A',4),('SO(10)','D',5)):
        top=40.;T=kinds(k,n,top);Z[nm]=T;f=lambda c:(T[:,0]*np.exp(-c*T[:,1])).sum()-need;c=brentq(f,.02 if n<3 else .1,20);print(nm,'kinds',len(T),'smallest',sorted(map(tuple,np.round(T[1:],3)))[:2],'cost of one unit c = %.4f, last kinds bring %.0e'%(c,(T[:,0]*np.exp(-c*T[:,1]))[T[:,1]>top*.8].sum()),'| strength alpha = %.4f x w'%(2*c/4/math.pi))
    U=lambda c,q=1/6:np.exp(-c*(q*np.arange(-4000,4001))**2).sum();c1=brentq(lambda c:U(c,1.)-need,1e-4,5);print('one angle alone, whole charges: c = %.4f, alpha = %.4f x w'%(c1,2*c1/4/math.pi))
    f=lambda c:(Z['SU(3)'][:,0]*np.exp(-c*Z['SU(3)'][:,1])).sum()*(Z['SU(2)'][:,0]*np.exp(-c*Z['SU(2)'][:,1])).sum()*U(c*3/5)-need
    c=brentq(f,.05,20);print('the three known forces with one strength: c = %.4f, alpha = %.4f x w'%(c,2*c/4/math.pi))
    print('to compare: at the highest pitch the three known forces have about 1/50, 1/49 and 1/34 (with the usual unit of the third)')
    for a,b in((.0204,'SU(3)'),(.0204,'SU(2)')):
        for w in(1,5):cc=a*4*math.pi/2/w;T=kinds('A',2 if b=='SU(3)' else 1,150 if b=='SU(3)' else 900);print('   with the strength seen, w =',w,b,'brings %.0f'%(T[:,0]*np.exp(-cc*T[:,1])).sum())
    for nm,al in(('SU(3)',None),):
        T=Z['SU(3)'];c=brentq(lambda c:(T[:,0]*np.exp(-c*T[:,1])).sum()-need,.02,20)
        for w in(1,2,5):a=2*c*w/4/math.pi;print('   SU(3) with six kinds of quarks, w =',w,'alpha %.3f: becomes strong at %.1e of the cell\'s own pitch. Seen: about 1e-19 to 1e-18'%(a,math.exp(-2*math.pi/7/a)))
    print('\nwhat the three known forces would weigh on a cut, with the strengths they have at the highest pitch, and which number for the tilt would make up for it (1 is the law at its word, only 1, 3, 5 ... are allowed):')
    for w in(1,2,3,5):
        c3,c2,c1=[a*4*math.pi/2/w for a in(1/50,1/49,1/56)];T3=kinds('A',2,min(60/c3,400));T2=np.array([(n+1.,n*(n+2)/4) for n in range(2000)]);big=(T3[:,0]*np.exp(-c3*T3[:,1])).sum()*(T2[:,0]*np.exp(-c2*T2[:,1])).sum()*U(c1);print('   w =',w,'they weigh %.1e where %.1f is missing | tilt number %.2f'%(big,need,brentq(lambda g:(1/(1-math.exp(-math.pi*g))**2-1)*big-1,.1,30)))
