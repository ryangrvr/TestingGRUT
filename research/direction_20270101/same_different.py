"""The relation 'both halves are the same' and its opposite, 'they are different', for N families.   python same_different.py
A = table of ties between N families. 'same' = the part that treats all families alike (one number), 'different' = the rest (N^2 - 1). Weight = tie x tie (there and back)."""
import numpy as np,sympy as sp,json
from scipy.optimize import brentq
print('A. how many ties say "different":',{N:N*N-1 for N in(1,2,3)})
print('B. demand: as much "different" as "same" (0 = 1 - 1). In the ties t_i of each family with itself: sum t^2 = (2/N) (sum t)^2')
t=sp.symbols('t1:5',real=True)
for N in(1,2,3,4):
    q=sp.expand(sum(x*x for x in t[:N])-sp.Rational(2,N)*sum(t[:N])**2);print('   %d famil%s: 0 = %s'%(N,'y' if N==1 else 'ies',sp.factor(q)),{1:'-> nothing at all',2:'-> one of the two has no weight',3:'-> all three can have weight',4:'-> also possible'}[N])
e,mu,ta,dt=.51099895,105.6583755,1776.93,.09
f=lambda x:(e+mu+x)-2/3*(np.sqrt(e)+np.sqrt(mu)+np.sqrt(x))**2;p=brentq(f,500,5000);share=lambda *m:sum(np.sqrt(m))**2/3/sum(m)
print('C. electron, muon, tau: from the first two and the demand the third weighs %.3f. Measured %.2f +- %.2f: off by %.1f sigma. Share of "same": %.6f +- %.6f'%(p,ta,dt,(p-ta)/dt,share(e,mu,ta),abs(share(e,mu,ta+dt)-share(e,mu,ta))))
rg=np.random.default_rng(1);m=np.exp(rg.uniform(np.log(.5),np.log(2e5),(4000000,3)));s=np.sqrt(m).sum(1)**2/3/m.sum(1);w=abs(share(e,mu,ta)-.5)+abs(share(e,mu,ta+dt)-share(e,mu,ta));print('   by chance three weights come so close to one half in %.0e of cases'%np.mean(abs(s-.5)<w))
print('D. does it hold elsewhere? share of "same":  up kind %.3f   down kind %.3f  (quark weights as usually given)'%(share(.00216,1.273,172.5),share(.0047,.0935,4.183)))
d21,d31=7.5e-5,2.52e-3;nu=lambda m1:(m1,np.sqrt(m1**2+d21),np.sqrt(m1**2+d31));print('   neutrinos, lightest without weight: %.3f; to get one half, one tie has to be negative:'%share(*nu(0.)),end=' ');g=lambda m1:(-np.sqrt(m1)+sum(np.sqrt(nu(m1)[1:])))**2/3/sum(nu(m1))-.5;m1=brentq(g,1e-7,3e-3);print('lightest %.5f eV, all three %.4f eV'%(m1,sum(nu(m1))))
print('E. the weak point. The weights change with the distance at which one looks. At the Z (0.48657, 102.718, 1746.2) the share is %.5f, no longer one half: off by %.1e, while the measured spread is only %.0e'%(share(.48657,102.718,1746.2),abs(share(.48657,102.718,1746.2)-.5),abs(share(e,mu,ta+dt)-share(e,mu,ta))))
yl=np.array([e,mu,ta]);print('F. in the law of 1.0 the weight is one tie, not tie x tie. Then the share of "same" would be %.3f and nothing special'%(yl.sum()**2/3/(yl**2).sum()))
