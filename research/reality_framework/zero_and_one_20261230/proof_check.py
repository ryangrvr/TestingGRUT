"""The reviewer's proof of the floor, and the interruption between two speeds.   python proof_check.py"""
import numpy as np
from scipy.integrate import solve_ivp
from history import A,J,q
rng=np.random.default_rng(1);bad=0;low=9
for _ in range(20000):
    n=np.zeros(J+1);k=rng.integers(1,8);n[rng.integers(1,J+1,k)]=np.exp(rng.normal(0,3,k));r=q*q*n;d=-r;d[:-1]+=r[1:];M=q@n;S=r.sum();a=A@n;a1=A@d;I=np.zeros(J+1);I[1:]=a[1:]-a[:-1];K=np.zeros(J+1);K[1:]=a1[1:]-a1[:-1]
    W=(r*I*I).sum();lhs=W+(q*q*d*I*I+2*r*I*K).sum()+2*W*S/M;p=np.r_[0,I[:-1]];j=np.maximum(q,1);rhs=(r*((q-1)**2*(I-p)**2+2*q*(I-M/(2*j))**2+2*S/M*(I-M*M/(2*S))**2))[1:].sum();bad=max(bad,abs(lhs/rhs-1) if rhs>1e-9*W else abs(lhs-rhs)/W);low=min(low,n@A@n/M**2*((lhs-W)/W))
print('identity holds to %.0e in 20000 mixtures; lowest (color-1) x steps left %.4f'%(bad,low))
for B,m in((.01,3.4e-5),(.01,4.3e-5),(.003,3.4e-6)):
    k=(.5+2*B/(1+m)+B*B/2/m)/55;Mf=lambda t:np.exp(-t)+B*np.exp(-m*t);S=lambda t:np.exp(-t)+B*m*np.exp(-m*t)
    s=solve_ivp(lambda t,y:[S(t)-4*y[0]*(Mf(t)+y[0])**2/k,(Mf(t)+y[0])**2/k],(0,40/m),[k/4,0],method='LSODA',rtol=1e-9,atol=1e-14,t_eval=np.r_[0,np.geomspace(1e-3,40/m,40001)]);acc=Mf(s.t)>s.y[0];c=np.where(acc[1:]!=acc[:-1])[0];print('%g slow for 100, speed %.1e: space speeds up until step %.1f, slows down until %.1f, speeds up again until %.1f'%(100*B,m,*[s.y[1][i] for i in c[:3]]))
