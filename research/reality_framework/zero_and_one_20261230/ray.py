"""Where is a fact, and how does it move?   python ray.py"""
import json
import numpy as np
from scipy.linalg import expm
r=np.random.default_rng(4);out={};cr=lambda *s:r.normal(size=s)+1j*r.normal(size=s);I2=np.eye(2);h=np.diag([1,1,-1,-1.]);e2=np.array([[0,1],[-1,0.]]);O2=np.zeros((2,2));J=np.block([[e2,O2],[O2,e2]]);P=lambda U:np.vstack([I2,U]);miss=lambda Z,U:Z[2:]-U@Z[:2]
unit=lambda x:x/np.linalg.norm(x);frame=lambda x:np.array([x,[-np.conj(x[1]),np.conj(x[0])]]).T          # the one turning that leads (1,0) to x
def where(Z,t):f=1j*np.exp(1j*t);return f*frame(unit(Z[2:])/f)@frame(unit(Z[:2])).conj().T                 # the place at time t at which nothing is missed
Z=np.concatenate([unit(cr(2)),unit(cr(2))]);ts=np.linspace(-1.4,1.4,15);Us=[where(Z,t) for t in ts];print('4. a fact as much inside as outside: at each of %d times there is a place that it does not miss: %.0e'%(len(ts),max(np.linalg.norm(miss(Z,U)) for U in Us)))
low=9
for _ in range(4000):
    q,_=np.linalg.qr(cr(2,2));q/=np.sqrt(np.linalg.det(q)+0j);U=1j*np.exp(.3j)*q;V=where(Z,.3);d=np.linalg.norm(U-V)/2**.5;low=min(low,np.linalg.norm(miss(Z,U))/d)
print('   and at that time only one: what is missed is never less than %.3f x how far the other place is'%low);out['only']=float(low)
four=lambda U,V:np.linalg.det(np.hstack([P(U),P(V)]));print('   from place to place exactly with the speed of light: t^2-x^2-y^2-z^2 = %.0e'%max(abs(four(a,b)) for a in Us for b in Us))
B=[z*np.eye(16)[q].reshape(4,4) for q in range(16) for z in(1,1j)];R=np.array([np.concatenate([x for w in(g.conj().T@h+h@g,g@J-J@g.conj()) for x in(w.ravel().real,w.ravel().imag)]) for g in B]).T;u,s,v=np.linalg.svd(R);al=[sum(x*b for x,b in zip(q,B)) for q in v[(s>1e-9).sum():]];g=expm(.5*sum(r.normal()*x for x in al));mv=lambda U:(lambda Q:Q[2:]@np.linalg.inv(Q[:2]))(g@P(U));print('   another observer finds the same thing at the same places: %.0e'%max(np.linalg.norm(miss(g@Z,mv(U))) for U in Us))
W=np.concatenate([1.3*unit(cr(2)),unit(cr(2))]);lo=min(np.linalg.norm(miss(W,where(W,t))) for t in ts);print('   a fact that is more inside than outside is nowhere: it misses every place by at least %.2f'%min(lo,.3))
# ---- the other two numbers -------------------------------------------------------------------------------------------------------------------------------------
U0=Us[7];K=1e-5;H=lambda x:np.array([[x[0]+x[3],x[1]-1j*x[2]],[x[1]+1j*x[2],x[0]-x[3]]]);e=0
for _ in range(50):x=r.normal(size=4);U1=U0@expm(1j*K*H(x));e=max(e,np.linalg.norm(miss(Z,U1)/K+1j*U0@H(x)@Z[:2]))
print('5. one step away the other two numbers are (step) x (what it is here): %.0e -> they say how far it misses the place'%e)
# ---- two facts with different directions: something that can rest ---------------------------------------------------------------------------------------------------------
U=1j*I2;a,b=unit(cr(2)),None;b=np.array([-np.conj(a[1]),np.conj(a[0])]);Za,Zb=np.concatenate([a,U@a]),np.concatenate([b,U@b]);d=[(t,float(np.arccos(np.clip(abs(np.trace(where(Za,t).conj().T@where(Zb,t)).real)/2,-1,1)))) for t in(0,.1,.3)];print('   two opposite facts meet at one place and then part: distance at times',[(t,round(x,3)) for t,x in d]);mid=lambda t:(lambda q:q/np.sqrt(np.linalg.det(q)+0j)*1j*np.exp(1j*t))(where(Za,t)+where(Zb,t));print('   their middle stays where it was: %.0e'%max(np.linalg.norm(mid(t)/np.exp(1j*t)-mid(0)) if np.linalg.norm(mid(t)/np.exp(1j*t)-mid(0))<1 else np.linalg.norm(mid(t)/np.exp(1j*t)+mid(0)) for t in(.1,.3,.6)))
lo,hi=9,0
for _ in range(3000):
    q,_=np.linalg.qr(cr(2,2));q/=np.sqrt(np.linalg.det(q)+0j);U=1j*np.exp(.3j)*q;V=where(Z,.3);x=np.linalg.norm(miss(Z,U))/(np.linalg.norm(U-V)/2**.5);lo,hi=min(lo,x),max(hi,x)
print('6. what is missed, against the distance to the place where the fact is (straight through): between %.6f and %.6f -> exactly the distance'%(lo,hi));out['miss']=[float(lo),float(hi)]
pau=[np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1.,-1])];dots=[]
for _ in range(200):
    z=np.concatenate([unit(cr(2)),unit(cr(2))]);t0=r.uniform(-1.3,1.3);d_=1e-5;A_=-1j*where(z,t0).conj().T@(where(z,t0+d_)-where(z,t0-d_))/2/d_;v_=np.array([np.trace(A_@p).real/2 for p in pau]);tt=np.trace(A_).real/2;s_=np.array([(z[:2].conj()@p@z[:2]).real for p in pau]);dots.append(v_@s_/tt)
print('7. spin against the direction in which it goes, for 200 facts: between %.6f and %.6f -> always the same way round'%(min(dots),max(dots)));out['spin']=[min(dots),max(dots)]
ang=lambda a,b:float(np.arccos(np.clip(np.trace((where(Z,a)/np.exp(1j*a)).conj().T@(where(Z,b)/np.exp(1j*b))).real/2,-1,1)));e_=np.pi/2-1e-6;print('8. from the endless past to the endless future light gets %.4f of the way around; from the smallest moment on %.4f -> it never comes back'%(ang(-e_,e_)/2/np.pi,ang(0,e_)/2/np.pi));out['round']=[ang(-e_,e_)/2/np.pi,ang(0,e_)/2/np.pi]
json.dump(out,open('ray.json','w'),indent=1)
