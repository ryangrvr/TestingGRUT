"""How far are two places apart, and what kind of space is it?   python size.py"""
import json
import numpy as np
from scipy.linalg import expm
r=np.random.default_rng(1);out={};I2=np.eye(2);h=np.diag([1,1,-1,-1.]);e2=np.array([[0,1],[-1,0.]]);O2=np.zeros((2,2));J=np.block([[e2,O2],[O2,e2]])
pau=[I2,np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1.,-1])];cr=lambda *s:r.normal(size=s)+1j*r.normal(size=s);P=lambda U:np.vstack([I2,U]);four=lambda U,V:np.linalg.det(np.hstack([P(U),P(V)]))
B=[z*np.eye(16)[k].reshape(4,4) for k in range(16) for z in(1,1j)]
def alg(cond):                                                   # real numbers of turnings g (small) with cond(g)=0
    R=np.array([np.concatenate([x for c in cond(b) for x in(np.ravel(c).real,np.ravel(c).imag)]) for b in B]).T;u,s,v=np.linalg.svd(R);return [sum(x*b for x,b in zip(q,B)) for q in v[(s>1e-9).sum():]]
keepsign=lambda g:[g.conj().T@h+h@g];tenth=lambda g:[g@J-J@g.conj()]                                       # the tenth change is v -> J v* ; it goes with inside/outside
G=alg(lambda g:keepsign(g)+tenth(g));cnt=lambda L:(np.linalg.matrix_rank(np.array([np.r_[(g-g.conj().T).ravel().real,(g-g.conj().T).ravel().imag] for g in L]),tol=1e-9),np.linalg.matrix_rank(np.array([np.r_[(g+g.conj().T).ravel().real,(g+g.conj().T).ravel().imag] for g in L]),tol=1e-9));print('1. turnings that keep "inside or outside" and the tenth change: %d, turns and speeds'%len(G),cnt(G))
def rU():q,_=np.linalg.qr(cr(2,2));return q*np.exp(1j*r.uniform(0,7))
mv=lambda g,U:(lambda Q:Q[2:]@np.linalg.inv(Q[:2]))(g@P(U));form=lambda U:np.linalg.det(I2)-np.linalg.det(U);z=lambda U,V:four(U,V)/form(U)/form(V)
w=0;im=0
for _ in range(200):g=expm(.4*sum(r.normal()*x for x in G));U,V=rU(),rU();a,b=z(U,V),z(mv(g,U),mv(g,V));w=max(w,abs(a-b)/abs(a));im=max(im,abs(a.imag)/abs(a))
g=expm(.4*sum(r.normal()*x for x in alg(keepsign)));U,V=rU(),rU();print('   two places alone now have a separation on which all agree: %.0e, a true number: %.0e;  without the tenth change they do not: %.2f'%(w,im,abs(z(U,V)-z(mv(g,U),mv(g,V)))/abs(z(U,V))))
# ---- the shape: U = e^{2 i n} times a turning; size of space at time n, and own time ----------------------------------------------------------------------
su=lambda a,m:expm(1j*a*sum(x*p for x,p in zip(m,pau[1:])));at=lambda n,a,m=(0,0,1):1j*np.exp(1j*n)*su(a,m)   # n=0: smallest size;  far away is where det U = 1
small=1e-4;sp=lambda n:np.sqrt(abs(z(at(n,0),at(n,small)))).real/small;tm=lambda n:np.sqrt(abs(z(at(n,0),at(n+small,0)))).real/small;sg=(np.sign(z(at(.3,0),at(.3,small)).real),np.sign(z(at(.3,0),at(.3+small,0)).real));ns=np.linspace(-1.5,1.5,3001);T=np.concatenate([[0],np.cumsum([tm((a+b)/2)*(b-a) for a,b in zip(ns,ns[1:])])]);T-=np.interp(0,ns,T);sz=np.array([sp(n) for n in ns]);H=2.0;f=[(t,np.interp(t,T,sz)/sp(0)) for t in(-1,-.5,0,.5,1)]
print('2. between and in time have opposite signs:',sg[0]!=sg[1],'; size of space at own time:',[(t,round(float(x),4)) for t,x in f],'; cosh(2t):',[round(float(np.cosh(2*t)),4) for t in(-1,-.5,0,.5,1)]);out['size']=[[t,float(x)] for t,x in f]
print('   far out it grows by the same factor in equal times: it speeds up for ever, with one length and no other number')
# ---- one place: who leaves it alone, and how does matter turn there? ----------------------------------------------------------------------------------------
Q=P(1j*I2)/2**.5;Pj=np.eye(4)-Q@Q.conj().T;St=alg(lambda g:keepsign(g)+tenth(g)+[Pj@g@Q]);gm=np.array([[np.trace(a@b).real for b in St] for a in St]);ev=np.linalg.eigvalsh(gm);print('3. who leaves one place alone: %d = %d turns + %d speeds, as at the fifth look'%(len(St),(ev<-1e-9).sum(),(ev>1e-9).sum()));out['one place']=[len(St),int((ev<-1e-9).sum()),int((ev>1e-9).sum())]
rest=np.linalg.svd(Pj)[0][:,:2];gg=expm(.7*sum(c*x for c,x in zip((.3,-.8,.5,.9,-.2,.6),St)));ch=[np.trace(W.conj().T@gg@W) for W in(Q,rest)];print('   the four numbers of a state fall there into two and two; do they turn alike: %s, or one like the mirror image of the other: %s'%(np.isclose(ch[0],ch[1]),np.isclose(ch[0],np.conj(ch[1]))));out['mirror']=bool(np.isclose(ch[0],np.conj(ch[1])) and not np.isclose(ch[0],ch[1]))
json.dump(out,open('size.json','w'),indent=1)
