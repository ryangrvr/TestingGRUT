"""Does a difference bend space? And can the first one come by itself?   python weight.py"""
import json
import numpy as np
from scipy.linalg import expm,logm
out={};n=60;a=np.diag(np.sqrt(np.arange(1,n)),1);x=.9;th=np.diag(np.exp(-x*np.arange(n)));th/=np.trace(th);K=x*np.diag(np.arange(n))
print('two waves, equally strong, their directions of swing turned by an angle against each other')
al=1.4
for d in(0,30,60,90):
    t=np.radians(d);print('   %2d degrees: told apart from each other %.3f; energy %.3f; told apart from nothing %.3f'%(d,np.sqrt(1-np.exp(-2*al**2*(1-np.cos(t)))),al**2,x*al**2*(np.cos(t)**2+np.sin(t)**2)))
def rel(r,s):
    f=lambda q:(lambda w:float(sum(p*np.log(p) for p in w if p>1e-15)))(np.linalg.eigvalsh(q));return f(r)+np.trace(r@K).real+np.log(sum(np.exp(-x*np.arange(n))))
print('a wave against the warm nothing (one mode): strength, energy x 1/temperature, told apart from nothing')
for al in(.5,1.,2.):D=expm(al*(a.T-a));r=D@th@D.T;print('   %.1f: %.4f %.4f'%(al,x*al*al,rel(r,th)))
r=a.T@th@a;r/=np.trace(r);print('one single photon more: energy part %.4f, told apart from nothing %.4f -> not equal'%(np.trace((r-th)@K),rel(r,th)))
# ---- the first distinction: beside itself (1,1), and what it sees when it looks at itself, V|1> = (|1,1> - sum |e,e>)/sqrt 8 ------------
s=np.zeros(64);s[0]=1;v=np.zeros(64);v[0]=1;v[[9*i for i in range(1,8)]]=-1;v/=8**.5;H=np.outer(v,v)
def tie(q):e=np.linalg.svd(q.reshape(8,8),compute_uv=False)**2;return -sum(p*np.log2(p) for p in e if p>1e-14)
print('the law is "it sees itself". time, share that is no longer what it was, tie between the two in bits')
for t in(0,np.pi/4,np.pi/2,np.pi,3*np.pi/2,2*np.pi):q=expm(-1j*H*t)@s;print('   %.2f  %.4f  %.3f'%(t,1-abs(s@q)**2,tie(q)))
out['most']=1-abs(s@expm(-1j*H*np.pi)@s)**2;q=expm(-1j*H*1.3)@v;print('starting from what it sees: share changed %.0e;  alone, with nothing beside it: it sees 1, and it is 1: changed 0'%(1-abs(v@q)**2));json.dump(out,open('weight.json','w'),indent=1)
