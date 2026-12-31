"""Many things at once: every state is a question, there or not there.   python many.py"""
import json
import numpy as np
from scipy.linalg import expm
out={};s3=np.diag([1.,-1]);I=np.eye(2);dn=np.array([[0,1.],[0,0]])
one=lambda p,m:np.array([[p,m],[m,-p]],float)                       # one thing: two halves, push p, turned round at rate m
P=[-1.,0.,1.];E=np.concatenate([np.linalg.eigvalsh(one(p,1.)) for p in P]);print('1. tones of one thing:',np.round(E,3).tolist())
low=lambda n:sum(min(0,e*n) for e in E);print('   lowest energy if at most n can be in the same state:',{n:round(float(low(n)),2) for n in(1,2,10,1000)},'-> there is a lowest one only if n is limited; with the minus on exchange n = 1');out['lowest']={n:float(low(n)) for n in(1,2,10,1000)}
a=dn;H=.5*((a+a.T)@(a+a.T)+(1j*(a.T-a))@(1j*(a.T-a)));N=40;b=np.diag(np.sqrt(np.arange(1,N)),1);Hb=.5*((b+b.T)@(b+b.T)/2+(1j*(b.T-b))@(1j*(b.T-b))/2)
print('   light, one tone of 1: energies with a minus on exchange',np.round(np.linalg.eigvalsh(H),3).tolist(),'(always the same: it could carry nothing); without',np.round(np.linalg.eigvalsh(Hb)[:5],3).tolist(),'...');out['light']=[np.linalg.eigvalsh(H).tolist(),np.linalg.eigvalsh(Hb)[:4].tolist()]
def ops(n):
    L=[]
    for k in range(n):
        m=np.eye(1)
        for j in range(n):m=np.kron(m,s3 if j<k else dn if j==k else I)
        L.append(m)
    return L
c=ops(6);lift=lambda h:sum(h[i,j]*c[i].T@c[j] for i in range(6) for j in range(6) if h[i,j]);h=lambda A:np.block([[one(p-A,1.) if i==j else np.zeros((2,2)) for j,_ in enumerate(P)] for i,p in enumerate(P)])
def modes(A):
    w,V=np.linalg.eigh(h(A));up=[V[:,k]@np.array([x for x in c]).reshape(6,-1) for k in range(6)];up=[x.reshape(64,64) for x in up];return [x for x,e in zip(up,w) if e>0],[x for x,e in zip(up,w) if e<0]
w,V=np.linalg.eigh(lift(h(0.)));psi=V[:,0].astype(complex);A=lambda t:3.*(1+np.tanh(t*2))/2;ts=np.linspace(-4,4,801);dt=ts[1]-ts[0];num=[]
for t in ts:
    psi=expm(-1j*dt*lift(h(A(t+dt/2))))@psi if abs(t)<3 or True else psi
    if any(abs(t-x)<1e-9 for x in(-4.,0.,4.)):
        u,d=modes(A(t+dt));q=lambda o:float((psi.conj()@o@psi).real);things=sum(q(x.T@x) for x in u);opp=sum(q(x@x.T) for x in d);num.append((round(float(t),1),round(things,4),round(opp,4)))
print('2. a changing force, starting from nothing: (time, things, opposite things):',num,'-> they come in pairs, and the difference stays');out['pairs']=num
print('   total chance:',round(float((psi.conj()@psi).real),10));json.dump(out,open('many.json','w'),indent=1)
