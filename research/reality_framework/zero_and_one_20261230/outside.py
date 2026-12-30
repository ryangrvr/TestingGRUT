"""If the outside is what no word can reach, its entropy is that of the horizon, S = 8 pi^2 M^2/H^2. What does the pattern in the oldest light say about it?
Checked on worked examples of a burst: strength of the pattern x (gain of S per step) = 2, strength of the ripples x S = 16.   python outside.py"""
import json
import numpy as np
from scipy.integrate import solve_ivp
def burst(V,dV,f0):                                             # one field rolling down V, exact equations, M = 1, steps are e-folds of size
    H2=lambda f,p:V(f)/(3-p*p/2)
    g=lambda n,y:[y[1],-(3-y[1]**2/2)*(y[1]+dV(y[0])/V(y[0]))]
    e=lambda n,y:y[1]**2/2-1
    e.terminal=True;s=solve_ivp(g,(0,2000),[f0,-dV(f0)/V(f0)],events=e,rtol=1e-11,atol=1e-13,dense_output=True);N=s.t[-1];out=[]
    for left in(60,50):
        n=N-left;S=lambda n:8*np.pi**2/H2(*s.sol(n));h=1e-2;d=(S(n+h)-S(n-h))/(2*h);f,p=s.sol(n);eps=p*p/2
        P=H2(f,p)/(8*np.pi**2*eps);T=2*H2(f,p)/np.pi**2;out.append((left,P*d,T*S(n)))
    return out
for nm,V,dV,f in(('f^2',lambda f:f**2,lambda f:2*f,18.),('f^(2/3)',lambda f:f**(2/3),lambda f:2/3*f**(-1/3),12.),('Starobinsky',lambda f:(1-np.exp(-(2/3)**.5*f))**2,lambda f:2*(1-np.exp(-(2/3)**.5*f))*(2/3)**.5*np.exp(-(2/3)**.5*f),5.8)):
    print(nm,[(a,round(b,6),round(c,6)) for a,b,c in burst(V,dV,f)])
P=2.1e-9;gain=2/P;r=.034;S=16/(r*P);now=8*np.pi**2*(2.435e27/1.4433e-33)**2/.6888
o=dict(gain_per_step=gain,gain_rises_by=[1-.9682,1-.9728],entropy_at_least=S,share_per_step_at_most=gain/S,same_share_every_step_needs_ripples=[8*(1-.9682),8*(1-.9728)],entropy_at_the_end=now)
print({k:(v if isinstance(v,list) else float('%.3g'%v)) for k,v in o.items()});json.dump(o,open('outside.json','w'),indent=1)
