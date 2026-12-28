"""Three exact things for SOUND_OF_ZERO.md, sections 1 to 4: the reviewer's identity from bare integrals, steps without preference, half of a pair on a ring, and how many contacts a full list needs. Looked at, not frozen.    python sound_facts.py     a few seconds"""
import numpy as np
if 1:
    from fractions import Fraction as F
    from math import comb,factorial as f
    from scipy.integrate import quad
    # 1. gain of each kind of turn, straight from the integral over all turns, no recursion. A turn is theta on the three-sphere, weight 2/pi sin^2, character sin((k+1)th)/sin th
    def gain(m,k):
        p=lambda t:((1+np.cos(t))/2)**m;s=lambda t:2/np.pi*np.sin(t)**2;ch=lambda t:np.sin((k+1)*t)/np.sin(t)/(k+1)
        return quad(lambda t:p(t)*s(t)*ch(t),1e-12,np.pi-1e-12,epsabs=1e-13)[0]/quad(lambda t:p(t)*s(t),0,np.pi,epsabs=1e-13)[0]
    print('largest miss of the gain formula',max(abs(gain(m,k)-f(m)*f(m+2)/(f(m-k)*f(m+k+2))) for m in range(1,12) for k in range(m+1)))
    print('largest miss of the identity from integrals alone',max(abs(1-gain(m-1,k)/gain(m,k)-k*(k+2)/(m*(m+2))) for m in range(2,12) for k in range(m-1)))
    # 2. by hand: (m-k)(m+k+2)=m(m+2)-k(k+2)
    print('algebra',all((m-k)*(m+k+2)==m*(m+2)-k*(k+2) for m in range(80) for k in range(80)))
    # 3. how many contacts does a full list need? the unevenness of the pitches is at least one over the number of contacts
    for d,nm in((1,'phases'),(2,'directions'),(3,'turns'),(4,'four'),(5,'five')):
        def need(M):
            mult=lambda k:comb(k+d,d)-(comb(k+d-2,d) if k>=2 else 0);l=[(F(k*(k+d-1)),mult(k)) for k in range(M+1)];N=sum(c for _,c in l);a=sum(x*c for x,c in l);b=sum(x*x*c for x,c in l);return N,float(1/(N*b/a**2-1))
        print(nm,'contacts needed at',[need(M) for M in(3,5,6,7,11,200)],'limit d(d+4)/4 =',d*(d+4)/4)
rng=np.random.default_rng(7);chi=lambda k,t:np.sin((k+1)*t)/np.sin(t)/(k+1)
print('A. steps with no preference. What is lost per step for each kind of turn, over what the first kind loses. k(k+2)/3 is',[round(k*(k+2)/3,2) for k in range(1,6)])
t=np.linspace(1e-6,np.pi-1e-6,200001);w=np.sin(t)**2
def loss(f):f=f*w;return [1-(f*chi(k,t)).sum()/f.sum() for k in range(1,6)]
for nm,g in(('one sharp angle',lambda s:np.exp(-((t-s)/(s*.05))**2)),('any angle up to s',lambda s:(t<s)*1.),('a wild mixture',lambda s:np.abs(np.sin(5*t/s))*np.exp(-t/s*2)*(t<3*s))):
    for s in(1.5,.5,.1,.02):l=loss(g(s));print('  ',nm,'step',s,[round(x/l[0],3) for x in l])
l=loss(np.ones_like(t));print('   a jump to anywhere',[round(x/l[0],3) for x in l])
print('B. one half of a pair that is zero goes round a ring of four. Its turn on the way is g. The energies of the whole, for g and for -g')
def H(g,n,L=4):# spin n/2 hopping on a ring; the whole turn g sits on one link
    d=len(g);A=np.zeros((L*d,L*d),complex)
    for i in range(L):j=(i+1)%L;u=g if i==L-1 else np.eye(d);A[j*d:j*d+d,i*d:i*d+d]-=u;A[i*d:i*d+d,j*d:j*d+d]-=u.conj().T
    return np.linalg.eigvalsh(A)
S=[np.array(x)/2 for x in([[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]])];q=2**-.5;V=[np.array([[0,q,0],[q,0,q],[0,q,0]]),np.array([[0,-1j*q,0],[1j*q,0,-1j*q],[0,1j*q,0]]),np.diag([1,0,-1.])]
from scipy.linalg import expm
for a in(0.,1.,2.,3.):
    u=rng.normal(size=3);u/=np.linalg.norm(u);g=expm(-1j*a*sum(x*y for x,y in zip(u,S)));G=expm(-1j*a*sum(x*y for x,y in zip(u,V)));m=expm(-1j*(a+2*np.pi)*sum(x*y for x,y in zip(u,V)))
    print('   turn %.1f  x=%.3f'%(a,np.trace(g).real/2),'half: lowest %.4f and %.4f'%(H(g,1)[0],H(-g,1)[0]),'| whole one: %.4f and %.4f'%(H(G,2)[0],H(m,2)[0]),'| line, not a ring:',np.round(np.linalg.eigvalsh(np.diag([-1.]*3,1)+np.diag([-1.]*3,-1))[0],4),'for every g')
    s=np.array([1,0]);p=np.mean([np.linalg.norm(v+g@v)**2/4 for v in (lambda z:z/np.linalg.norm(z,axis=1)[:,None])(rng.normal(size=(20000,2))+1j*rng.normal(size=(20000,2)))]);print('      stays and goes round at once: found together again with chance %.3f, (1+x)/2=%.3f'%(p,(1+np.trace(g).real/2)/2))
