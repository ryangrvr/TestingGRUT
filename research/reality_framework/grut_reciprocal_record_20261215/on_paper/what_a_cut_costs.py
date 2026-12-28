"""What does a cut cost if a contact in space is a boost? For REAL_TIME.md, section 3. Exact sums.    python what_a_cut_costs.py     seconds; writes what_a_cut_costs.json"""
import os,json,math
from scipy.optimize import brentq
import numpy as np
from math import lgamma
HERE=os.path.dirname(os.path.abspath(__file__));pi=math.pi;R={}
R['held over what must be held, contacts of one size, turns and boosts']={str(k):[round(math.log(2*k+1)/(2*pi*k),4),round((2*pi*k+math.log(k)-math.log(2)+math.log1p(-math.exp(-4*pi*k)))/(2*pi*k),4)] for k in(1,3,10,100,1000)}
x=1-2**-.5;u=x*x/(1-x*x);R['three walls of one cell on the cut: share that is lost']=dict(turns=3*u*u+u**3,boosts=0.)
f=lambda p,z:z*.5*(1/(p-2*pi)**2-1/(p+2*pi)**2)-1;R['any number of contacts, each with a name: held over what must be held, for a price z per contact']={str(z):round(brentq(lambda p:f(p,z),2*pi*(1+1e-9),2*pi*60)/(2*pi),4) for z in(.01,.1,1.)}
def unnamed(K,z=1.):n=np.arange(1,int(20*K**(2/3))+50);a=np.array([m*math.log(z/2)+(2*m-1)*math.log(K)-lgamma(2*m)-lgamma(m+1) for m in n]);b=a.max();p=np.exp(a-b);return (2*pi*K+b+math.log(p.sum()))/(2*pi*K),float((n*p).sum()/p.sum())
R['any number of contacts, none with a name: held over what must be held, and how many contacts']={str(K):[round(unnamed(K)[0],5),round(unnamed(K)[1],1)] for K in(10,100,1000,10000)}
json.dump(R,open(f'{HERE}/what_a_cut_costs.json','w'),indent=1);print(json.dumps(R,indent=1))
