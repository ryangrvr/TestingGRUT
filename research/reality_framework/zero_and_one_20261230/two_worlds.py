"""Two worlds with the same matter, the same light, the same energy and the same speed of expansion. Only the relations in their pairs differ.   python two_worlds.py
Pairs stand still in space like dust (no pressure). The rates are those of memory.py; G is the rate of one emitter alone."""
import json
import numpy as np
from scipy.integrate import solve_ivp
f=lambda x:np.sinc(x/np.pi);out={}
def world(sign,kd,GH=1.,T=4.,grow=False):                  # time in 1/H at the start; m, r in units of the first density
    def g(t,s):
        m,r,a=s;h=np.sqrt(m+r);q=GH*(1+sign*f(kd*(a if grow else 1.)));return[-3*h*m-q*m,-4*h*r+q*m,h*a]
    return solve_ivp(g,(0,T),[1,0,1],rtol=1e-11,atol=1e-14,t_eval=np.linspace(0,T,4001))
p,m,n=[world(s,np.pi/2) for s in(1,-1,0)];h=lambda s:np.sqrt(s.y[0]+s.y[1])
print('at the start: same expansion',h(p)[0]==h(m)[0],', same slowing down',abs((h(p)[1]-h(p)[0])-(h(m)[1]-h(m)[0]))<1e-5)
for t in(1000,2000,4000):print('after %.0f/H: size +%.4f  none %.4f  -%.4f ; light share + %.2f - %.2f'%(t/1000,p.y[2,t],n.y[2,t],m.y[2,t],p.y[1,t]/h(p)[t]**2,m.y[1,t]/h(m)[t]**2))
# second derivative of the density with ln a: T'' differs by -(difference of the transfer) for dust, not by -4 times it
d=lambda s:np.gradient(np.gradient(s.y[0]+s.y[1],np.log(s.y[2])),np.log(s.y[2]))
out['size after 4/H']=[float(x.y[2,-1]) for x in(p,n,m)];e=1e-3;a=world(1,np.pi/2,T=e);b=world(-1,np.pi/2,T=e);A=(d(a)-d(b))[50];print('difference of the second change of density / difference of transfer: %.3f'%(A/(2*f(np.pi/2))))
# space stretches the pair: the minus relation holds its light back until the loop opens
for GH in(10,100,1000):
    g=lambda N,y:[-GH*np.exp(1.5*N)*(1-f(.02*np.exp(N)))*y[0]];x=np.linspace(0,8,80001);c=np.cumsum(-g(x,[1.])[0]) *(x[1]-x[0]);i=np.argmin(abs(c-np.log(2)))
    k=.02*np.exp(x[i]);j=np.log(1+1.5*np.log(2)/GH)/1.5;out[f'released, G/H={GH}']=[float(k),float(x[i]),float(j)];print('G/H=%d: half of the light held by - comes out after %.2f steps of growth, when kd=%.2f; without a relation after %.4f steps'%(GH,x[i],k,j))
json.dump(out,open('two_worlds.json','w'),indent=1)
