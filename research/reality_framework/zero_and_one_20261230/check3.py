"""The review's other numbers.   python check3.py"""
import numpy as np
from scipy.linalg import expm
s=np.r_[np.full(8,9/128),np.full(56,1/128)];K=-np.log(s)
for ep in(.1,.01,.001):r=(1-ep)*s+ep/64;D=(r*np.log(r/s)).sum();print('weak push %.3f: energy part/(push) %.5f (7/16 ln 9 = %.5f), told apart/(push^2) %.4f (7/18 = %.4f)'%(ep,((r-s)*K).sum()/ep,7/16*np.log(9),D/ep**2,7/18))
c=np.array([1,-7**.5])/8**.5;H=np.outer(c,c);r=np.random.default_rng(0);bad=0
for _ in range(3000):
    x=r.normal(size=2)+1j*r.normal(size=2);x/=np.linalg.norm(x);p=(x.conj()@H@x).real;q=r.random()
    if q<.5:a=c*np.exp(1j*r.uniform(0,7))*8**-.5+np.array([7**.5,1])/8**.5*(7/8)**.5*np.exp(1j*r.uniform(0,7));x,p=a,1/8
    m=max(abs((x+(np.exp(-1j*t)-1)*c*(c@x))[0])**2 for t in np.linspace(0,2*np.pi,2001));bad+=abs(m-((p/8)**.5+(7*(1-p)/8)**.5)**2)>1e-5
print('nearest to blank = (sqrt(p/8)+sqrt(7(1-p)/8))^2, which is 1 only for p=1/8: exceptions',bad,'of 3000')
b=np.array([0,1.]);print('from the other start: never closer to blank than %.4f (7/16)'%max(abs((b+(np.exp(-1j*t)-1)*c*(c@b))[0])**2 for t in np.linspace(0,7,5000)))
from scipy.integrate import quad
print('T ln T speeds up for ever, light goes',['%.2f'%quad(lambda T:1/(T*np.log(T)),2,10.**k,limit=900)[0] for k in(2,3,4)],'without end;  T^2+sin 2T, growth turns again and again, light goes',['%.3f'%quad(lambda T:1/(T*T+np.sin(2*T)),2,10.**k,limit=900)[0] for k in(2,3,4)])
n=22;a=np.diag(np.sqrt(np.arange(1,n)),1);x=1.2;p=np.exp(-x*np.arange(n));p/=p.sum();al=.8;E=x*(np.add.outer(np.arange(n),np.arange(n))).ravel();sig=np.outer(p,p).ravel()
def wave(t):D=np.kron(expm(al*np.cos(t)*(a.T-a)),expm(al*np.sin(t)*(a.T-a)));return (D*sig)@D.T
R0=wave(0)
for d in(0,30,60,90):R=wave(np.radians(d));w=np.linalg.eigvalsh(R);w=w[w>1e-15];print('two real waves, %2d degrees: told apart from each other %.3f, from the warm nothing %.4f, energy/temperature %.4f'%(d,abs(np.linalg.eigvalsh(R-R0)).sum()/2,(w*np.log(w)).sum()-(np.diag(R)*np.log(sig)).sum(),x*al*al))
