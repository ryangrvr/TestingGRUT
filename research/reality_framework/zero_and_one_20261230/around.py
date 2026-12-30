"""Can light that carries a record come back? And does growth give time its direction?   python around.py"""
import json
import numpy as np
from scipy.integrate import quad
out={}
# ---- 1. a closed box, L=1, c=1: light is unchanged by growth if time is counted as distance gone, chi = int dt/a -------------
f=lambda x:np.exp(-((x%1-.1)/.02)**2)
x=np.linspace(0,1,2001);print('box that does not grow: packet after one round differs by %.0e, at the place of departure after half a round: %.0e'%(abs(f(x-1)-f(x)).max(),f(.1-.5)))
print('growing box, size ~ t^p, light sent at t=1, box 3 light-units around: comes back at')
for p in(.5,2/3,1,1.2,2):
    L=3.;tot=np.inf if p<=1 else 1/(p-1);t=(1+(1-p)*L)**(1/(1-p)) if p<1 else(np.exp(L) if p==1 else((1+(1-p)*L)**(1/(1-p)) if L<tot else None));print('   p=%.2f: all the way it can ever go %s -> %s'%(p,'without end' if tot==np.inf else '%.1f'%tot,'t=%.1f'%t if t else 'never'))
# ---- 2. our world, measured numbers (Planck 2018) ------------------------------------------------------------------------------
H0=67.4;Om=.315;Or=9.2e-5;OL=1-Om-Or;cH=299792.458/H0*3.2616e-3;E=lambda a:np.sqrt(Or/a**4+Om/a**3+OL)
past=cH*quad(lambda a:1/(a*a*E(a)),1e-12,1,limit=500)[0];fut=cH*quad(lambda u:1/E(1/u),0,1)[0];print('our world, billion light years: from the beginning until now %.1f, from now to the end of time %.1f, together %.1f; once around is more than 89.2'%(past,fut,past+fut));out['light']=[past,fut,past+fut]
ne=.0224*1.878e-26/1.6726e-27*(1-.245/2);sig=6.652e-29;tau=ne*sig*cH*9.461e24*quad(lambda a:1/(a**4*E(a)),1,np.inf)[0];print('free electrons now %.2f per cubic metre; of the light sent out now into empty space, share that ever meets one: %.1e'%(ne,tau));out['met']=tau
R=cH/np.sqrt(OL)*9.461e24;al=1/137.036
for d in(1e-6,1.):print('an electron in two places %.0e m apart, settled by the edge of the world alone: about %.0e s (age of the world 4.4e17 s)'%(d,R**3/(3e8*4*np.pi*al*d*d)))
# ---- 3. direction: a closed chain with a law that has none, blank at one moment ----------------------------------------------------
n=10;r=np.random.default_rng(1);X=np.array([[0,1],[1,0.]]);Z=np.diag([1.,-1]);I=np.eye(2)
def op(o,i):
    m=np.eye(1)
    for k in range(n):m=np.kron(m,o.get(k-i,I))
    return m
H=sum(op({0:Z,1:Z},i) for i in range(n-1))+sum(.9*op({0:X},i)+.5*op({0:Z},i) for i in range(n));w,U=np.linalg.eigh(H);v=np.ones(1)
for k in range(n):a=r.uniform(0,2*np.pi);v=np.kron(v,[np.cos(a),np.sin(a)])
def known(s):                                                  # how much each place is tied to the rest, in bits, on the average
    t=0
    for k in range(n):m=s.reshape(2**k,2,-1);q=np.einsum('aib,ajb->ij',m,m.conj());e=np.linalg.eigvalsh(q);t-=sum(x*np.log2(x) for x in e if x>1e-14)
    return t/n
T=[-6,-3,-1,-.5,0,.5,1,3,6];print('ties at time',T,':',['%.2f'%known(U@(np.exp(-1j*w*t)*(U.T@v))) for t in T]);json.dump(out,open('around.json','w'),indent=1)
